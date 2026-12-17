import os, csv, math
BASE = '.'
SRC = 'data/dhs/kr_field_audit.csv'
RES = os.path.join(BASE, 'results')
CC2NAME = {'BF': 'Burkina Faso', 'CM': 'Cameroon', 'CD': 'Congo Democratic Republic', 'ET': 'Ethiopia', 'KE': 'Kenya', 'ML': 'Mali', 'MZ': 'Mozambique', 'NG': 'Nigeria', 'SD': 'Sudan'}
MAIN = {('BF', 2021), ('CD', 2013), ('CD', 2023), ('ML', 2018), ('ML', 2023), ('NG', 2018), ('CM', 2018), ('MZ', 2022), ('KE', 2022)}
Z_A = 1.959963984540054
Z_B = 0.8416212335729143

def fnum(x):
    try:
        return float(x)
    except Exception:
        return None

def mde_pp(p0, n, deff=1.0):
    if n <= 0 or not 0 < p0 < 1:
        return None
    d = 0.0005
    for _ in range(20000):
        p1 = p0 - d
        if p1 <= 0:
            d *= 1.1
            continue
        req = (Z_A + Z_B) ** 2 * (p0 * (1 - p0) + p1 * (1 - p1)) / (d * d) * deff
        if req <= n:
            return d * 100
        d *= 1.002
    return None
rows = list(csv.DictReader(open(SRC, encoding='utf-8')))
out = []
for r in rows:
    cc = r['cc']
    year = fnum(r.get('year_v007'))
    year = int(year) if year else None
    is_main = (cc, year) in MAIN if year else False
    z = fnum(r.get('p_zerodose'))
    n = fnum(r.get('n_valid_h3'))
    note = []
    if r['verdict'] != 'PASS':
        note.append('缺' + (r.get('missing_vars') or '?'))
    if year and year < 2000:
        note.append('2000年前调查')
    if year == 2016 and cc == 'ET':
        note.append('Ethiopia 2016')
    out.append(dict(country=CC2NAME.get(cc, cc), cc=cc, year=year, dta_file=r['dta_file'], n_rows=r.get('n_rows', ''), h2_label=r.get('lab_h2', ''), h3_label=r.get('lab_h3', ''), h7_label=r.get('lab_h7', ''), h9_label=r.get('lab_h9', ''), b3_has=r.get('has_b3', ''), v024_has=r.get('has_v024', ''), n_valid_h3=r.get('n_valid_h3', ''), zero_dose_n=r.get('n_zerodose', ''), p_zero_dose=round(z, 6) if z is not None else '', strict_n=r.get('n_strict', ''), strict_denom=r.get('n_valid_strict', ''), p_strict=round(fnum(r.get('p_strict')), 6) if fnum(r.get('p_strict')) is not None else '', verdict=r['verdict'], main_sample='Y' if is_main else 'N', note='; '.join(note)))
cols = ['country', 'cc', 'year', 'dta_file', 'n_rows', 'h2_label', 'h3_label', 'h7_label', 'h9_label', 'b3_has', 'v024_has', 'n_valid_h3', 'zero_dose_n', 'p_zero_dose', 'strict_n', 'strict_denom', 'p_strict', 'verdict', 'main_sample', 'note', 'deprecated_note']
DEPRECATED = '历法未纠正（v007 未换公历），；权威版本为 dhs_kr_field_audit_v2.csv'
with open(os.path.join(RES, 'dhs_kr_field_audit.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    for row in out:
        row['deprecated_note'] = DEPRECATED
        w.writerow(row)
main_rows = [o for o in out if o['main_sample'] == 'Y' and o['verdict'] == 'PASS']
tot_n = sum((fnum(o['n_valid_h3']) or 0 for o in main_rows))
tot_z = sum((fnum(o['zero_dose_n']) or 0 for o in main_rows))
p_pool = tot_z / tot_n if tot_n else None
sigma_pool = math.sqrt(p_pool * (1 - p_pool)) if p_pool else None
print('=== 主样本波次（ §4）===')
for o in sorted(main_rows, key=lambda x: (x['country'], x['year'])):
    print('  %-28s %d  n=%s  zero-dose=%s  p=%s' % (o['country'], o['year'], o['n_valid_h3'], o['zero_dose_n'], o['p_zero_dose']))
print('\npooled: N=%d, zero-dose=%d, p=%.5f, sigma=%.5f' % (tot_n, tot_z, p_pool, sigma_pool))
pm = []
for o in sorted(main_rows, key=lambda x: (x['country'], x['year'])):
    n = fnum(o['n_valid_h3'])
    p = fnum(o['p_zero_dose'])
    pm.append(dict(scope='single', unit='%s %d' % (o['country'], o['year']), n=int(n), p0=round(p, 5), sigma=round(math.sqrt(p * (1 - p)), 5), mde_pp_srs=round(mde_pp(p, n, 1.0), 3), mde_pp_deff2=round(mde_pp(p, n, 2.0), 3), anchor='—'))
pm.append(dict(scope='pooled', unit='MAIN 9 waves', n=int(tot_n), p0=round(p_pool, 5), sigma=round(sigma_pool, 5), mde_pp_srs=round(mde_pp(p_pool, tot_n, 1.0), 3), mde_pp_deff2=round(mde_pp(p_pool, tot_n, 2.0), 3), anchor='Sato 47.2%/OR0.55; Wang 0.73-1.80pp'))
for nn in [20000, 50000, 100000, 200000, int(tot_n)]:
    pm.append(dict(scope='N-curve', unit='N=%d' % nn, n=nn, p0=round(p_pool, 5), sigma=round(sigma_pool, 5), mde_pp_srs=round(mde_pp(p_pool, nn, 1.0), 3), mde_pp_deff2=round(mde_pp(p_pool, nn, 2.0), 3), anchor=''))
with open(os.path.join(RES, 'power_mde_pooled.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=['scope', 'unit', 'n', 'p0', 'sigma', 'mde_pp_srs', 'mde_pp_deff2', 'anchor'])
    w.writeheader()
    for r in pm:
        w.writerow(r)
print('\n=== MDE 复核（SRS / deff=2）===')
for r in pm:
    print('  %-9s %-32s n=%-7d p0=%.4f  MDE_srs=%s pp  MDE_deff2=%s pp' % (r['scope'], r['unit'], r['n'], r['p0'], r['mde_pp_srs'], r['mde_pp_deff2']))
print('\n已写 -> dhs_kr_field_audit.csv / power_mde_pooled.csv')
