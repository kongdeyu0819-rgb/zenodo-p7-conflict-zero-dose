import csv
import io
import os
import sys
import zipfile
from collections import defaultdict
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, 'results')
GED = os.path.join(BASE, 'data', 'raw', 'ged261-csv.zip')
CCS = ['BF', 'CM', 'CD', 'ET', 'KE', 'ML', 'MZ', 'NG']
UCDP2CC = {'Burkina Faso': 'BF', 'Cameroon': 'CM', 'DR Congo (Zaire)': 'CD', 'Ethiopia': 'ET', 'Kenya': 'KE', 'Mali': 'ML', 'Mozambique': 'MZ', 'Nigeria': 'NG'}

def read_map():
    per_wave = defaultdict(dict)
    dta2cc = {}
    for cc in CCS:
        p = os.path.join(RES, 'admin1_map_%s_final.csv' % cc)
        with open(p, encoding='utf-8-sig') as fh:
            for r in csv.DictReader(fh):
                dta = r['dhs_dta']
                dta2cc[dta] = cc
                name = (r['ucdp_adm1_raw'] or '').strip()
                uid = r['analysis_unit_id']
                if not name or name.startswith('(GED') or name.startswith('(none)'):
                    continue
                for one in [x.strip() for x in name.split(';') if x.strip()]:
                    lst = per_wave[dta].setdefault(one, [])
                    if uid not in lst:
                        lst.append(uid)
    fanout = [[dta, name, ';'.join(us)] for dta, mp in per_wave.items() for name, us in mp.items() if len(us) > 1]
    return (per_wave, dta2cc, fanout)

def gate_windows():
    w = {}
    with open(os.path.join(RES, 'admin1_match_rate.csv'), encoding='utf-8-sig') as fh:
        for r in csv.DictReader(fh):
            s = r['gate_window'].strip('[]').split(',')
            w[r['dhs_dta']] = (int(s[0]), int(s[1]))
    return w

def main():
    per_wave, dta2cc, fanout = read_map()
    if fanout:
        with open(os.path.join(RES, 'ucdp_mapping_conflicts.csv'), 'w', newline='', encoding='utf-8-sig') as fh:
            w = csv.writer(fh)
            w.writerow(['dhs_dta', 'ucdp_adm1_raw', 'analysis_unit_ids'])
            w.writerows(fanout)
        print('一地对多码（扇出，同一事件进入多个单元）: %d 行, 见 ucdp_mapping_conflicts.csv' % len(fanout))
    else:
        print('映射结构检查：全部为一地一码')
    cell = defaultdict(lambda: [0, 0])
    blank_by_wave = defaultdict(int)
    unmatched_by_wave = defaultdict(int)
    total_by_wave = defaultdict(int)
    placed_by_wave = defaultdict(int)
    z = zipfile.ZipFile(GED)
    with z.open('GEDEvent_v26_1.csv') as raw:
        rd = csv.reader(io.TextIOWrapper(raw, encoding='utf-8', newline=''))
        hdr = next(rd)
        i_c = hdr.index('country')
        i_y = hdr.index('year')
        i_a = hdr.index('adm_1')
        i_cs = hdr.index('code_status')
        i_d = hdr.index('date_start')
        i_b = hdr.index('best')
        for row in rd:
            if row[i_cs] != 'Clear':
                continue
            cc = UCDP2CC.get(row[i_c])
            if cc is None:
                continue
            adm = (row[i_a] or '').strip()
            ds = row[i_d]
            try:
                y = int(ds[0:4])
                mo = int(ds[5:7])
            except ValueError:
                continue
            try:
                best = float(row[i_b]) if row[i_b] else 0.0
            except ValueError:
                best = 0.0
            for dta, mapping in per_wave.items():
                if dta2cc[dta] != cc:
                    continue
                total_by_wave[dta] += 1
                if not adm:
                    blank_by_wave[dta] += 1
                    continue
                uids = mapping.get(adm)
                if not uids:
                    unmatched_by_wave[dta] += 1
                    continue
                placed_by_wave[dta] += 1
                mi = y * 12 + (mo - 1)
                for uid in uids:
                    cell[dta, uid, mi][0] += 1
                    cell[dta, uid, mi][1] += best
    rows = []
    for (dta, uid, mi), (ev, de) in sorted(cell.items(), key=lambda x: (x[0][0], x[0][1], x[0][2])):
        y, mo = divmod(mi, 12)
        rows.append([dta, dta2cc[dta], uid, y, mo + 1, '%04d-%02d' % (y, mo + 1), ev, round(de, 1)])
    out = os.path.join(RES, 'ucdp_unit_month.csv')
    with open(out, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh)
        w.writerow(['dhs_dta', 'cc', 'analysis_unit_id', 'year', 'month', 'yyyymm', 'events', 'deaths_best'])
        w.writerows(rows)
    print('单元×月 行数: %d -> %s' % (len(rows), out))
    gw = gate_windows()

    def in_win(dta, y):
        a, b = gw[dta]
        return a <= y <= b
    chk = []
    unit_sum_win = defaultdict(int)
    for (dta, uid, mi), (ev, de) in cell.items():
        y = mi // 12
        if in_win(dta, y):
            unit_sum_win[dta] += ev
    with open(os.path.join(RES, 'admin1_match_rate.csv'), encoding='utf-8-sig') as fh:
        for r in csv.DictReader(fh):
            dta = r['dhs_dta']
            expect = int(r['ucdp_win_events_mapped'])
            chk.append([dta, r['cc'], r['gate_window'], expect, unit_sum_win[dta], 'OK' if expect == unit_sum_win[dta] else 'MISMATCH', total_by_wave[dta], blank_by_wave[dta], unmatched_by_wave[dta]])
    p2 = os.path.join(RES, 'ucdp_unit_month_check.csv')
    with open(p2, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh)
        w.writerow(['dhs_dta', 'cc', 'gate_window', 'map_table_window_events', 'unit_month_window_events', 'verdict', 'ged_total_events_all_years', 'blank_adm1_events_all_years', 'unmatched_adm1_events_all_years'])
        w.writerows(chk)
    print('%-16s %-12s %8s %8s %s' % ('dta', 'window', 'map', 'unitmon', 'verdict'))
    for r in chk:
        print('%-16s %-12s %8d %8d %s' % (r[0], r[2], r[3], r[4], r[5]))
    bad = [r for r in chk if r[5] != 'OK']
    print('校验结论：%d/%d 波次一致（地图表=单元月表）' % (len(chk) - len(bad), len(chk)))
    print('注：CM 有 4 个地名一地对两码（Centre / Littoral 被 DHS 拆成首都与其余），扇出后同一事件进入两个单元，故 CM 的单元月合计会大于地图表口径。')
if __name__ == '__main__':
    main()
