import os
import csv
import io
import zipfile
from collections import defaultdict
BASE = '.'
RAW = os.path.join(BASE, 'data', 'raw')
RES = os.path.join(BASE, 'results')
CC2UCDP = {'BF': 'Burkina Faso', 'CM': 'Cameroon', 'CD': 'DR Congo (Zaire)', 'ET': 'Ethiopia', 'KE': 'Kenya', 'ML': 'Mali', 'MZ': 'Mozambique', 'NG': 'Nigeria'}
YM_MIN = (2005, 1)
YM_MAX = (2025, 12)

def ym_key(y, m):
    return y * 12 + (m - 1)

def ym_str(y, m):
    return '%04d-%02d' % (y, m)

def load_unit_aliases():
    alias = defaultdict(set)
    for cc in CC2UCDP:
        p = os.path.join(RES, 'admin1_map_%s_final.csv' % cc)
        if not os.path.exists(p):
            raise SystemExit('缺映射表: %s' % p)
        with open(p, encoding='utf-8-sig') as f:
            for r in csv.DictReader(f):
                if r['unmatched_flag']:
                    continue
                nm = r['ucdp_adm1_raw'].strip()
                if not nm:
                    continue
                alias[r['dhs_dta'], r['analysis_unit_id']].add(nm)
    return alias

def load_units():
    out = []
    p = os.path.join(RES, 'admin1_analysis_units.csv')
    with open(p, encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            out.append((r['cc'], r['dhs_dta'], r['analysis_unit_id'], r['dhs_region_label'], int(r['n_rows_dhs_unit'] or 0), r['unmatched_flag']))
    return out

def scan_ged(alias_by_name):
    zpath = os.path.join(RAW, 'ged261-csv.zip')
    z = zipfile.ZipFile(zpath)
    inner = [n for n in z.namelist() if n.lower().endswith('.csv')][0]
    lo, hi = (ym_key(*YM_MIN), ym_key(*YM_MAX))
    ev = defaultdict(int)
    de = defaultdict(int)
    ev1 = defaultdict(int)
    with z.open(inner) as rawf:
        rdr = csv.reader(io.TextIOWrapper(rawf, encoding='latin-1', newline=''))
        head = next(rdr)
        i_c = head.index('country')
        i_a = head.index('adm_1')
        i_d = head.index('date_start')
        i_s = head.index('code_status')
        i_best = head.index('best')
        i_t = head.index('type_of_violence')
        for row in rdr:
            if row[i_s] != 'Clear':
                continue
            key_name = (row[i_c], row[i_a].strip())
            units = alias_by_name.get(key_name)
            if not units:
                continue
            ds = row[i_d]
            try:
                y = int(ds[0:4])
                m = int(ds[5:7])
            except Exception:
                continue
            k = ym_key(y, m)
            if k < lo or k > hi:
                continue
            try:
                best = float(row[i_best])
            except Exception:
                best = 0.0
            tv = row[i_t]
            for dta, uid in units:
                cell = (dta, uid, ym_str(y, m))
                ev[cell] += 1
                de[cell] += best
                if tv == '1':
                    ev1[cell] += 1
    return (ev, de, ev1)

def main():
    units = load_units()
    alias = load_unit_aliases()
    name2units = defaultdict(set)
    for (dta, uid), names in alias.items():
        for nm in names:
            cc = dta[:2]
            name2units[CC2UCDP[cc], nm].add((dta, uid))
    print('单元数:', len(units), '| 别名对数:', len(alias), '| UCDP 名字键:', len(name2units))
    ev, de, ev1 = scan_ged(name2units)
    print('非零单元格:', len(ev))
    out1 = os.path.join(RES, 'panel_unit_month_exposure.csv')
    rows_written = 0
    with open(out1, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['cc', 'dhs_dta', 'analysis_unit_id', 'ym', 'events', 'deaths', 'events_type1', 'is_unmatched_unit'])
        for cc, dta, uid, label, nrow, flag in units:
            unm = 1 if flag else 0
            for k in range(ym_key(*YM_MIN), ym_key(*YM_MAX) + 1):
                y, m = divmod(k, 12)
                ys = ym_str(y, m + 1)
                cell = (dta, uid, ys)
                w.writerow([cc, dta, uid, ys, ev.get(cell, 0), round(de.get(cell, 0.0), 1), ev1.get(cell, 0), unm])
                rows_written += 1
    print('面板行数:', rows_written, '->', out1)
    agg = defaultdict(lambda: dict(units=0, nz_units=0, cells=0, zero_cells=0, events=0, deaths=0.0, max_ev=0, um=0))
    for cc, dta, uid, label, nrow, flag in units:
        a = agg[dta]
        a['cc'] = cc
        a['units'] += 1
        if flag:
            a['um'] += 1
            continue
        has = 0
        for k in range(ym_key(*YM_MIN), ym_key(*YM_MAX) + 1):
            y, m = divmod(k, 12)
            cell = (dta, uid, ym_str(y, m + 1))
            n = ev.get(cell, 0)
            a['cells'] += 1
            if n == 0:
                a['zero_cells'] += 1
            else:
                has += 1
                a['events'] += n
                a['deaths'] += de.get(cell, 0.0)
                a['max_ev'] = max(a['max_ev'], n)
        if has:
            a['nz_units'] += 1
    out2 = os.path.join(RES, 'panel_exposure_summary.csv')
    with open(out2, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['cc', 'dhs_dta', 'n_units', 'n_unmatched_units', 'n_units_with_events', 'unit_month_cells', 'zero_event_cells', 'pct_zero_event_cells', 'total_events', 'total_deaths', 'max_events_per_unit_month'])
        for dta in sorted(agg):
            a = agg[dta]
            pct = 100.0 * a['zero_cells'] / a['cells'] if a['cells'] else 0
            w.writerow([a['cc'], dta, a['units'], a['um'], a['nz_units'], a['cells'], a['zero_cells'], round(pct, 2), a['events'], round(a['deaths'], 1), a['max_ev']])
    print('摘要 ->', out2)
    out3 = os.path.join(RES, 'panel_unit_aliases.csv')
    with open(out3, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['dhs_dta', 'analysis_unit_id', 'n_aliases', 'ucdp_aliases'])
        for dta, uid in sorted(alias):
            w.writerow([dta, uid, len(alias[dta, uid]), '; '.join(sorted(alias[dta, uid]))])
    print('别名 ->', out3)
    print('\n%-14s %5s %5s %9s %10s %8s' % ('dta', 'units', 'nz', 'cells', 'zero%', 'events'))
    for dta in sorted(agg):
        a = agg[dta]
        pct = 100.0 * a['zero_cells'] / a['cells'] if a['cells'] else 0
        print('%-14s %5d %5d %9d %9.1f%% %8d' % (dta, a['units'], a['nz_units'], a['cells'], pct, a['events']))
if __name__ == '__main__':
    main()
