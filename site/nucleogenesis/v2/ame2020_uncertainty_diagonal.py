#!/usr/bin/env python3
"""Diagonal uncertainty propagation for Sn, S2n and Qalpha from AME2020.

Each observable is a linear combination of atomic mass excesses:
  Sn     = D(Z,N-1) + D(n) - D(Z,N)
  S2n    = D(Z,N-2) + 2 D(n) - D(Z,N)
  Qalpha = D(Z,N) - D(Z-2,N-2) - D(4He)
The standard uncertainty is sqrt(sum c_i^2 sigma_i^2). Mass covariances are
omitted, so these are approximations, not the evaluated AME2020 uncertainties
of derived quantities (AME2020 publishes its own Sn, S2n and Qalpha tables).

Usage: python ame2020_uncertainty_diagonal.py mass_1.mas20.txt out.csv [summary.json]
Standard library only.
"""
import argparse
import csv
import json
import math
import statistics
from pathlib import Path


def parse(raw):
    rows = {}
    for line in raw.decode("ascii").splitlines():
        try:
            n, z, a = (int(line[i:j]) for i, j in ((4, 9), (9, 14), (14, 19)))
            s, u = line[28:42].strip(), line[42:54].strip()
            if a != n + z or a < 1 or "#" in s or "#" in u:
                continue
            m, unc = float(s), float(u)
            if not (math.isfinite(m) and math.isfinite(unc)):
                continue
        except ValueError:
            continue
        if (z, n) in rows:
            raise ValueError("Duplicate nuclide")
        rows[z, n] = (m, unc)  # keV
    return rows


def combine(terms, rows):
    """terms: list of (coefficient, (Z, N)) -> (MeV, sigma_MeV).

    Coefficients of the same nuclide are added before squaring, so that a
    nuclide appearing twice (e.g. 8Be -> 4He + 4He) is not treated as two
    independent measurements.
    """
    coeff = {}
    for c, key in terms:
        coeff[key] = coeff.get(key, 0) + c
    value = sum(c * rows[k][0] for k, c in coeff.items())
    sigma = math.sqrt(sum((c * rows[k][1]) ** 2 for k, c in coeff.items()))
    return value / 1000, sigma / 1000


def derive(rows):
    nt, he = (0, 1), (2, 2)
    for (z, n) in rows:
        if min(z, n) < 1:
            continue
        out = [z, n, z + n]
        k1, k2, ka = (z, n - 1), (z, n - 2), (z - 2, n - 2)
        for terms in (
            [(1, k1), (1, nt), (-1, (z, n))] if k1 in rows else None,
            [(1, k2), (2, nt), (-1, (z, n))] if k2 in rows else None,
            [(1, (z, n)), (-1, ka), (-1, he)] if ka in rows else None,
        ):
            out += [None, None] if terms is None else list(combine(terms, rows))
        yield out


def summarize(table):
    names = ("Sn", "S2n", "Qalpha")
    result = {}
    for i, name in enumerate(names):
        sig = sorted(r[4 + 2 * i] * 1000 for r in table if r[4 + 2 * i] is not None)
        result[name] = {
            "n": len(sig),
            "median_keV": statistics.median(sig),
            "p90_keV": sig[math.ceil(0.9 * len(sig)) - 1],
            "max_keV": sig[-1],
        }
    return result


def self_test():
    r = {(0, 1): (8000, 3), (2, 2): (2000, 4), (4, 4): (10000, 0), (4, 3): (5000, 0), (4, 2): (1000, 0)}
    x = next(x for x in derive(r) if x[:2] == [4, 4])
    assert x[3] == 3.0 and abs(x[4] - 0.003) < 1e-12
    assert x[5] == 7.0 and abs(x[6] - 0.006) < 1e-12
    assert x[7] == 6.0 and abs(x[8] - 0.008) < 1e-12  # 8Be: coefficient -2 on 4He


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mass_file", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("summary", type=Path, nargs="?")
    a = p.parse_args()
    self_test()
    table = list(derive(parse(a.mass_file.read_bytes())))
    with a.output.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Z", "N", "A", "Sn_MeV", "Sn_sigma_diag_MeV", "S2n_MeV", "S2n_sigma_diag_MeV",
                    "Qalpha_MeV", "Qalpha_sigma_diag_MeV"])
        for row in table:
            w.writerow(row[:3] + ["" if x is None else f"{x:.9f}" for x in row[3:]])
    if a.summary:
        a.summary.write_text(json.dumps(summarize(table), indent=2) + "\n")
    print(json.dumps(summarize(table), indent=2))
