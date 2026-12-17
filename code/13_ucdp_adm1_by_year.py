import os
import csv
import io
import zipfile
from collections import defaultdict
BASE = '.'
RAW = os.path.join(BASE, 'data', 'raw')
RES = os.path.join(BASE, 'results')
TARGETS = {'Burkina Faso', 'Cameroon', 'DR Congo (Zaire)', 'Ethiopia', 'Kenya', 'Mali', 'Mozambique', 'Nigeria', 'Sudan'}
YEAR_MIN = 2005

def main():
    zpath = os.path.join(RAW, 'ged261-csv.zip')
    z = zipfile.ZipFile(zpath)
    inner = [n for n in z.namelist() if n.lower().endswith('.csv')][0]
    cell = defaultdict(int)
    with z.open(inner) as raw:
        rdr = csv.reader(io.TextIOWrapper(raw, encoding='latin-1', newline=''))
        head = next(rdr)
        i_c = head.index('country')
        i_a = head.index('adm_1')
        i_y = head.index('year')
        i_s = head.index('code_status')
        for row in rdr:
            if row[i_s] != 'Clear':
                continue
            c = row[i_c]
            if c not in TARGETS:
                continue
            try:
                y = int(float(row[i_y]))
            except Exception:
                continue
            if y < YEAR_MIN:
                continue
            cell[c, row[i_a].strip(), y] += 1
    out = os.path.join(RES, 'ucdp_adm1_year.csv')
    with open(out, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh)
        w.writerow(['ucdp_country', 'adm_1', 'year', 'clear_events'])
        for c, a, y in sorted(cell):
            w.writerow([c, a, y, cell[c, a, y]])
    print('rows:', len(cell), '->', out)
    per = defaultdict(lambda: defaultdict(int))
    for (c, a, y), n in cell.items():
        if y >= 2008:
            per[c][a] += n
    print('\n=== 2008+ 有事件的 adm1 单元数 / 事件量 ===')
    for c in sorted(per):
        tot = sum(per[c].values())
        print('  %-18s units=%3d events=%6d' % (c, len(per[c]), tot))
if __name__ == '__main__':
    main()
