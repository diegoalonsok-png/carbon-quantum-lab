#!/usr/bin/env python3
"""Compare derived Sn, S2n and Qalpha (and their diagonal uncertainties) with
the official AME2020 reaction-energy tables rct1.mas20 and rct2.mas20.

Usage:
  python ame2020_uncertainty_diagonal.py mass_1.mas20.txt derived.csv
  python ame2020_official_comparison.py rct1.mas20 rct2.mas20 derived.csv out.csv summary.json

Values flagged '#' (extrapolated) or '*' (not calculable) in the official
tables are skipped. The uncertainty ratio is diagonal / official; the official
uncertainties of AME2020 account for correlations between masses.
Standard library only.
"""
import csv
import json
import math
import statistics
import sys


def read_rct(path, cols):
    out = {}
    with open(path, encoding="ascii") as f:
        for line in f:
            line = line.rstrip("\n")
            if len(line) < 20 or not line[1:4].strip().isdigit():
                continue
            try:
                a, z = int(line[1:4]), int(line[8:11])
            except ValueError:
                continue
            rec = {}
            for i, name in enumerate(cols):
                field = line[12 + 22 * i:12 + 22 * (i + 1)].split()
                if len(field) == 2 and "#" not in field[0] and "*" not in field[0]:
                    rec[name] = (float(field[0]), float(field[1]))
            out[z, a - z] = rec
    return out


def quantile(sorted_values, q):
    # linear interpolation between order statistics (as numpy/pandas default)
    pos = (len(sorted_values) - 1) * q
    lo, hi = math.floor(pos), math.ceil(pos)
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (pos - lo)


def main(rct1, rct2, derived, out_csv, out_json):
    r1 = read_rct(rct1, ["S2n", "S2p", "Qalpha", "Q2B", "Qep", "QBn"])
    r2 = read_rct(rct2, ["Sn", "Sp", "Q4B", "Qda", "Qpa", "Qna"])
    with open(derived, newline="") as f:
        der = list(csv.DictReader(f))
    rows = []
    for obs, src in (("Sn", r2), ("S2n", r1), ("Qalpha", r1)):
        for r in der:
            if not r[f"{obs}_MeV"]:
                continue
            key = (int(r["Z"]), int(r["N"]))
            official = src.get(key, {}).get(obs)
            if official is None:
                continue
            value = float(r[f"{obs}_MeV"]) * 1000
            sig = float(r[f"{obs}_sigma_diag_MeV"]) * 1000
            ratio = sig / official[1] if official[1] > 0 else None
            rows.append([obs, key[0], key[1], sum(key), value, official[0], value - official[0], sig, official[1], ratio])
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["observable", "Z", "N", "A", "derived_keV", "official_keV", "diff_keV",
                    "sigma_diag_keV", "sigma_official_keV", "sigma_ratio"])
        for r in rows:
            w.writerow(r[:4] + ["" if x is None else f"{x:.6g}" for x in r[4:]])
    summary = {}
    for obs in ("Sn", "S2n", "Qalpha"):
        g = [r for r in rows if r[0] == obs]
        rr = sorted(r[9] for r in g if r[9] is not None)
        summary[obs] = {
            "n_matched": len(g),
            "max_abs_diff_keV": max(abs(r[6]) for r in g),
            "n_abs_diff_gt_official_sigma": sum(abs(r[6]) > r[8] + 5e-4 for r in g),
            "ratio_median": statistics.median(rr),
            "ratio_p95": quantile(rr, 0.95),
            "ratio_min": rr[0],
            "ratio_max": rr[-1],
            "frac_ratio_gt_1p1": sum(x > 1.1 for x in rr) / len(rr),
            "frac_ratio_gt_2": sum(x > 2 for x in rr) / len(rr),
            "frac_ratio_lt_0p9": sum(x < 0.9 for x in rr) / len(rr),
        }
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
