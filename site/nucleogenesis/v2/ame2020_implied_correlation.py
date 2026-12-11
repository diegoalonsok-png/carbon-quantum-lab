#!/usr/bin/env python3
"""Correlation between the two masses of each derived observable, implied by
the evaluated AME2020 uncertainty, with a rounding-aware consistency check.

For Sn, S2n (partner Z,N-1 / Z,N-2; neutron coefficient 1 / 2) and Qalpha
(partner Z-2,N-2; 4He coefficient 1):
    sigma_AME^2 = s1^2 + s2^2 + s_ref^2 - 2 rho s1 s2
so  rho = (s1^2 + s2^2 + s_ref^2 - sigma_AME^2) / (2 s1 s2),
neglecting correlations with the neutron and 4He masses, whose uncertainties
are below 0.001 keV. Every printed uncertainty is rounded; the interval of rho
over all rounding corners is reported, and a value is inconsistent only if the
whole interval lies outside [-1, 1].

Usage:
  python ame2020_implied_correlation.py mass_1.mas20.txt rct1.mas20 rct2.mas20 \
         ame2020_official_comparison.csv out.csv summary.json
Standard library only.
"""
import csv
import itertools
import json
import statistics
import sys


def half_ulp(text):
    text = text.strip()
    return 0.5 * 10 ** (-(len(text.split(".")[1]) if "." in text else 0))


def read_mass_sigmas(path):
    sig = {}
    with open(path, encoding="ascii") as f:
        for line in f:
            try:
                n, z, a = (int(line[i:j]) for i, j in ((4, 9), (9, 14), (14, 19)))
            except ValueError:
                continue
            s, u = line[28:42].strip(), line[42:54].strip()
            if a != n + z or "#" in s or "#" in u:
                continue
            try:
                sig[z, n] = (float(u), half_ulp(u))
            except ValueError:
                continue
    return sig


def read_rct_sigmas(path, cols):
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
            for i, name in enumerate(cols):
                field = line[12 + 22 * i:12 + 22 * (i + 1)].split()
                if len(field) == 2 and "#" not in field[0] and "*" not in field[0]:
                    out[name, z, a - z] = (float(field[1]), half_ulp(field[1]))
    return out


PARTNER = {"Sn": (0, -1, 1), "S2n": (0, -2, 2), "Qalpha": (-2, -2, 1)}


def rho(s1, s2, ref, so):
    return (s1 * s1 + s2 * s2 + ref * ref - so * so) / (2 * s1 * s2)


def main(mass, rct1, rct2, comparison, out_csv, out_json):
    sig = read_mass_sigmas(mass)
    off = {**read_rct_sigmas(rct1, ["S2n", "S2p", "Qalpha", "Q2B", "Qep", "QBn"]),
           **read_rct_sigmas(rct2, ["Sn", "Sp", "Q4B", "Qda", "Qpa", "Qna"])}
    with open(comparison, newline="") as f:
        comp = list(csv.DictReader(f))
    rows = []
    for r in comp:
        obs, z, n = r["observable"], int(r["Z"]), int(r["N"])
        dz, dn, c = PARTNER[obs]
        (s1, e1), (s2, e2) = sig[z, n], sig[z + dz, n + dn]
        if s1 == 0 or s2 == 0:
            continue
        sr, er = sig[0, 1] if obs != "Qalpha" else sig[2, 2]
        so, eo = off[obs, z, n]
        centre = rho(s1, s2, c * sr if obs != "Qalpha" else sr, so)
        corners = []
        for a, b, cr, o in itertools.product((s1 - e1, s1 + e1), (s2 - e2, s2 + e2),
                                             (max(sr - er, 0), sr + er), (max(so - eo, 0), so + eo)):
            a, b = max(a, 1e-12), max(b, 1e-12)
            corners.append(rho(a, b, c * cr if obs != "Qalpha" else cr, o))
        lo, hi = min(corners), max(corners)
        rows.append([obs, z, n, z + n, s1, s2, so, centre, lo, hi, float(r["sigma_ratio"]),
                     lo <= 1 + 1e-9 and hi >= -1 - 1e-9])
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["observable", "Z", "N", "A", "sigma_mass_keV", "sigma_partner_keV", "sigma_official_keV",
                    "rho_implied", "rho_lo_rounding", "rho_hi_rounding", "sigma_ratio", "consistent_with_abs_rho_le_1"])
        for r in rows:
            w.writerow(r[:4] + [f"{x:.6g}" for x in r[4:11]] + [r[11]])
    summary = {"n_pairs": len(rows), "n_inconsistent_after_rounding": sum(not r[11] for r in rows)}
    well = [r for r in rows if r[9] - r[8] < 0.1]  # rho determined to better than 0.1
    for obs in ("Sn", "S2n", "Qalpha"):
        g = [r[7] for r in well if r[0] == obs]
        summary[obs] = {"n_well_determined": len(g), "median_rho": statistics.median(g),
                        "frac_rho_gt_0p5": sum(x > 0.5 for x in g) / len(g),
                        "frac_rho_gt_0p9": sum(x > 0.9 for x in g) / len(g),
                        "frac_rho_lt_m0p1": sum(x < -0.1 for x in g) / len(g)}
    for lo, hi in ((0, 150), (150, 300)):
        g = [r[7] for r in well if r[0] == "Qalpha" and lo <= r[3] < hi]
        summary[f"Qalpha_A{lo}-{hi}"] = {"n": len(g), "median_rho": statistics.median(g),
                                         "frac_rho_gt_0p9": sum(x > 0.9 for x in g) / len(g)}
    resolved_negative = [r[:3] + [r[7], r[8], r[9]] for r in rows if r[9] < 0]
    summary["resolved_negative_rho"] = resolved_negative
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
