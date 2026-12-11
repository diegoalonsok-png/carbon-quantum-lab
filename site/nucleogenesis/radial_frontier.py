#!/usr/bin/env python3
"""Radial contraction atlas: point-Coulomb hydrogenlike 1s, Z=1..173.
No superluminal velocities are inferred. For Z*alpha >= 1, point-nucleus
Dirac radius and energy are undefined in this elementary model.
Nuclear radii use illustrative A=round(2.5*Z), not isotope predictions.
Python 3 standard library only.
"""
import csv
import math
import sys
ALPHA = 1/137.035999177
A0_FM = 52917.7210544
MC2_KEV = 510.99895069

def row(z):
    a = math.floor(2.5*z+0.5)
    rn = 1.2*a**(1/3)
    q = z*ALPHA
    rb = A0_FM/z
    g = math.sqrt(1-q*q) if q<1 else None
    rd = rb*g if g is not None else None
    return [z, a, rn, q, rb, rd,
            rd/rn if rd is not None else None,
            MC2_KEV*(1-g) if g is not None else None,
            "point_model_outside_domain" if g is None else
            ("hypothetical_Z_point_model" if z>118 else "point_model")]

HEADER = ["Z","illustrative_A","illustrative_nuclear_radius_fm",
          "Z_alpha_not_measured_velocity","bohr_scale_fm",
          "dirac_radial_mode_fm","radial_mode_over_nuclear_radius",
          "dirac_binding_keV","status"]
def self_test():
    assert len([row(z) for z in range(1,174)])==173
    assert 0<row(118)[5]<row(118)[4]
    assert row(137)[5]>0
    assert row(138)[5] is None and row(173)[5] is None
    assert all(row(z)[5]>row(z+1)[5] for z in range(1,137))
if __name__=="__main__":
    self_test()
    writer=csv.writer(sys.stdout)
    writer.writerow(HEADER)
    writer.writerows(row(z) for z in range(1,174))
