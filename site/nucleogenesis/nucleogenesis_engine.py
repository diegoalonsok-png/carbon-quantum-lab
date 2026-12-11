#!/usr/bin/env python3
"""CQL nuclear structure engine v1.0. Standard library only.
Model: liquid-drop SEMF, not evaluated nuclear masses or stellar yields.
Input CSV: Z, A, symbol, solar_number_pct (optional), solar_mass_pct (optional).
"""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean

MAGIC = {2, 8, 20, 28, 50, 82, 126}
COEFF = (15.75, 17.8, 0.711, 23.7, 34.0)


def calculate(z, a):
    if not (isinstance(z, int) and isinstance(a, int) and 1 <= z <= 118 and a >= z):
        raise ValueError('Require integers 1 <= Z <= 118 and A >= Z')
    n = a-z
    av, as_, ac, aa, ap = COEFF
    pairing = 0.0 if a % 2 else (1 if z % 2 == 0 else -1)*ap/a**0.75
    b = 0.0 if a == 1 else av*a-as_*a**(2/3)-ac*z*(z-1)/a**(1/3)-aa*(a-2*z)**2/a+pairing
    return dict(Z=z, A=a, N=n, electrons=z, neutron_excess=n-z,
                neutron_proton_ratio=n/z, asymmetry=(n-z)/a,
                magic_Z=z in MAGIC, magic_N=n in MAGIC,
                binding_model_MeV=b, binding_per_nucleon_model_MeV=b/a,
                mass_defect_model_u=b/931.49410242)


def ranks(xs):
    order = sorted(range(len(xs)), key=xs.__getitem__)
    out = [0.0]*len(xs)
    i = 0
    while i < len(xs):
        j = i+1
        while j < len(xs) and xs[order[j]] == xs[order[i]]:
            j += 1
        for k in range(i, j):
            out[order[k]] = (i+1+j)/2
        i = j
    return out


def pearson(x, y):
    if len(x) < 3:
        return None
    dx = [v-mean(x) for v in x]; dy = [v-mean(y) for v in y]
    den = math.sqrt(sum(v*v for v in dx)*sum(v*v for v in dy))
    return sum(a*b for a,b in zip(dx,dy))/den if den else None


def correlations(rows):
    data = [r for r in rows if r['solar_number_pct'] is not None and r['solar_number_pct'] > 0]
    y = ranks([r['solar_number_pct'] for r in data]); z = ranks([r['Z'] for r in data])
    for key in ('Z', 'asymmetry', 'neutron_proton_ratio', 'binding_per_nucleon_model_MeV'):
        x = ranks([r[key] for r in data]); rxy = pearson(x,y); rxz = pearson(x,z); ryz = pearson(y,z)
        den = math.sqrt(max(0,(1-rxz**2)*(1-ryz**2))) if rxz is not None and ryz is not None else 0
        partial = (rxy-rxz*ryz)/den if den > 1e-10 and rxy is not None else None
        print(f'{key}: n={len(data)}, Spearman={rxy}, partial controlling Z={partial}')
    print('Exploratory associations only; no inference of stellar recycling counts.')


def self_test():
    assert calculate(1,1)['binding_model_MeV'] == 0
    assert calculate(6,12)['asymmetry'] == 0
    assert calculate(82,208)['magic_Z'] and calculate(82,208)['magic_N']
    assert calculate(118,294)['N'] == 176
    assert abs(calculate(26,56)['binding_per_nucleon_model_MeV']-8.79) < 0.3
    assert ranks([1,2,2,4]) == [1,2.5,2.5,4]
    assert abs(pearson([1,2,3],[3,2,1])+1) < 1e-12
    try:
        calculate(6,5)
    except ValueError:
        pass
    else:
        raise AssertionError('Invalid nuclide accepted')
    print('8 self-tests passed; model sanity checks, not experimental validation.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path)
    p.add_argument('--output', type=Path, default=Path('nuclear_results.csv'))
    p.add_argument('--self-test', action='store_true')
    args = p.parse_args()
    if args.self_test:
        self_test()
    if not args.input:
        if not args.self_test:
            p.error('--input or --self-test required')
        return
    rows = []
    with args.input.open(newline='', encoding='utf-8-sig') as f:
        for src in csv.DictReader(f):
            r = calculate(int(src['Z']), int(src['A']))
            r['symbol'] = src.get('symbol','')
            for k in ('solar_number_pct','solar_mass_pct'):
                v = src.get(k,'').strip()
                r[k] = float(v) if v else None
            rows.append(r)
    if not rows:
        raise ValueError('Empty dataset')
    with args.output.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    correlations(rows)


if __name__ == '__main__':
    main()
