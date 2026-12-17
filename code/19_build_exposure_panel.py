import csv
import os
from collections import defaultdict
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, 'results')
TMP = 'data/dhs'
CCS = ['BF', 'CM', 'CD', 'ET', 'KE', 'ML', 'MZ', 'NG']
T = list(range(-12, 13))

def load_unit_index():
    idx = {}
    for cc in CCS:
        p = os.path.join(RES, 'admin1_map_%s_final.csv' % cc)
        with open(p, encoding='utf-8-sig') as fh:
            for r in csv.DictReader(fh):
                code = (r['dhs_code'] or '').strip()
                if not code:
                    continue
                idx[r['dhs_dta'], code] = (r['analysis_unit_id'], r['unmatched_flag'] or '')
    return idx

def load_events():
    ev = defaultdict(float)
    de = defaultdict(float)
    p = os.path.join(RES, 'ucdp_unit_month.csv')
    with open(p, encoding='utf-8-sig') as fh:
        for r in csv.DictReader(fh):
            k = (r['dhs_dta'], r['analysis_unit_id'], int(r['year']) * 12 + int(r['month']) - 1)
            ev[k] += float(r['events'])
            de[k] += float(r['deaths_best'])
    return (ev, de)

def main():
    unit_idx = load_unit_index()
    ev, de = load_events()
    rows = []
    with open(os.path.join(TMP, 'child_base.csv'), encoding='utf-8') as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    print('儿童底表行数:', len(rows))

    def f(x):
        try:
            v = float(x)
            return v
        except (TypeError, ValueError):
            return None

    def win(ev_table, dta, uid, b, lo, hi):
        s = 0.0
        for m in range(b + lo, b + hi + 1):
            s += ev_table.get((dta, uid, m), 0.0)
        return s
    out_fields = ['dhs_dta', 'cc', 'eyear', 'caseid', 'analysis_unit_id', 'unmatched_flag', 'unit_code', 'birth_ym', 'birth_year', 'birth_month', 'age_m', 'zero_dose', 'dtp3_zero', 'bcg_zero', 'meas_zero', 'chain_incomplete', 'b4', 'bord', 'v106', 'v190', 'v025', 'v501', 'mat_age_birth', 'v021', 'v022', 'w', 'ev_pre12', 'ev_post12', 'ev_pm24', 'ev_pm24_m1', 'ev_pm24_p1', 'ev_plac12', 'de_pre12', 'de_post12', 'de_pm24', 'de_pm24_m1', 'de_pm24_p1', 'de_plac12', 'any_pm24'] + ['ev_t%+d' % t for t in T]
    out = []
    n_drop_noage = n_drop_nounit = n_drop_age = 0
    for r in rows:
        age = f(r['age_m'])
        if age is None:
            n_drop_noage += 1
            continue
        if age < 12 or age > 35:
            n_drop_age += 1
            continue
        code = r['unit_code'] or ''
        hit = unit_idx.get((r['dhs_dta'], code))
        if not hit:
            n_drop_nounit += 1
            continue
        uid, flag = hit
        b = int(float(r['b3_ym']))
        dta = r['dhs_dta']
        ev_t = {t: ev.get((dta, uid, b + t), 0.0) for t in T}
        row = {'dhs_dta': dta, 'cc': r['cc'], 'eyear': r['eyear'], 'caseid': r['caseid'], 'analysis_unit_id': uid, 'unmatched_flag': flag, 'unit_code': code, 'birth_ym': b, 'birth_year': int(r['b3_year']), 'birth_month': int(r['b3_month']), 'age_m': int(age), 'zero_dose': r['zero_dose'], 'dtp3_zero': r['dtp3_zero'], 'bcg_zero': r['bcg_zero'], 'meas_zero': r['meas_zero'], 'chain_incomplete': r['chain_incomplete'], 'b4': r['b4'], 'bord': r['bord'], 'v106': r['v106'], 'v190': r['v190'], 'v025': r['v025'], 'v501': r['v501'], 'mat_age_birth': r['mat_age_birth'], 'v021': r['v021'], 'v022': r['v022'], 'w': r['w'], 'ev_pre12': win(ev, dta, uid, b, -12, -1), 'ev_post12': win(ev, dta, uid, b, 0, 11), 'ev_pm24_m1': win(ev, dta, uid, b, -13, 10), 'ev_pm24_p1': win(ev, dta, uid, b, -11, 12), 'ev_plac12': win(ev, dta, uid, b, -24, -13), 'de_pre12': win(de, dta, uid, b, -12, -1), 'de_post12': win(de, dta, uid, b, 0, 11), 'de_pm24_m1': win(de, dta, uid, b, -13, 10), 'de_pm24_p1': win(de, dta, uid, b, -11, 12), 'de_plac12': win(de, dta, uid, b, -24, -13)}
        row['ev_pm24'] = row['ev_pre12'] + row['ev_post12']
        row['de_pm24'] = row['de_pre12'] + row['de_post12']
        row['any_pm24'] = 1 if row['ev_pm24'] > 0 else 0
        for t in T:
            row['ev_t%+d' % t] = ev_t[t]
        out.append(row)
    p = os.path.join(TMP, 'child_analysis.csv')
    with open(p, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=out_fields)
        w.writeheader()
        for row in out:
            w.writerow(row)
    print('主样本行数: %d（丢：无月龄 %d、月龄不在 12–35 %d、单元未匹配 %d）' % (len(out), n_drop_noage, n_drop_age, n_drop_nounit))
    cell = defaultdict(lambda: [0, 0, 0.0, 0.0])
    for row in out:
        k = (row['dhs_dta'], row['analysis_unit_id'], row['birth_ym'])
        cell[k][0] += 1
        if row['zero_dose'] == '1':
            cell[k][1] += 1
        cell[k][2] += row['ev_pm24']
        cell[k][3] += float(row['w'] or 0)
    prow = []
    for (dta, uid, b), (n, nz, evs, ws) in sorted(cell.items()):
        y, mo = divmod(b, 12)
        prow.append([dta, uid, b, y, mo + 1, n, nz, round(nz / n, 5) if n else '', round(evs / n, 4), round(ws, 2)])
    p2 = os.path.join(RES, 'panel_unit_month.csv')
    with open(p2, 'w', newline='', encoding='utf-8-sig') as fh:
        w2 = csv.writer(fh)
        w2.writerow(['dhs_dta', 'analysis_unit_id', 'birth_ym', 'year', 'month', 'n_children', 'n_zero_dose', 'p_zero_dose', 'mean_ev_pm24', 'sum_weight'])
        w2.writerows(prow)
    print('单元×出生月 格数: %d -> %s' % (len(prow), p2))
    summ = defaultdict(lambda: dict(n=0, nv=0, nz=0, ev0=0, ev_pos=0, units=set(), cells=set()))
    for row in out:
        s = summ[row['dhs_dta']]
        s['n'] += 1
        if row['zero_dose'] not in ('', 'NA', None):
            s['nv'] += 1
            if row['zero_dose'] == '1':
                s['nz'] += 1
        if row['ev_pm24'] > 0:
            s['ev_pos'] += 1
        else:
            s['ev0'] += 1
        s['units'].add(row['analysis_unit_id'])
        s['cells'].add((row['analysis_unit_id'], row['birth_ym']))
    p3 = os.path.join(RES, 'panel_build_summary.csv')
    with open(p3, 'w', newline='', encoding='utf-8-sig') as fh:
        w3 = csv.writer(fh)
        w3.writerow(['dhs_dta', 'n_children', 'n_h3_valid', 'n_zero_dose', 'p_zero_dose', 'n_any_conflict_child', 'pct_any_conflict', 'n_units', 'n_unit_month_cells', 'mean_children_per_cell'])
        tot_n = tot_v = tot_z = 0
        tot_cells = 0
        for dta, s in sorted(summ.items()):
            w3.writerow([dta, s['n'], s['nv'], s['nz'], round(s['nz'] / s['nv'], 4) if s['nv'] else '', s['ev_pos'], round(100 * s['ev_pos'] / s['n'], 2), len(s['units']), len(s['cells']), round(s['n'] / len(s['cells']), 2)])
            tot_n += s['n']
            tot_v += s['nv']
            tot_z += s['nz']
            tot_cells += len(s['cells'])
        w3.writerow(['TOTAL', tot_n, tot_v, tot_z, round(tot_z / tot_v, 4), '', '', '', tot_cells, round(tot_n / tot_cells, 2)])
    print('总样本 %d，h3 有效 %d，zero-dose %d (%.2f%%)，单元×月格 %d' % (tot_n, tot_v, tot_z, 100 * tot_z / tot_v, tot_cells))
if __name__ == '__main__':
    main()
