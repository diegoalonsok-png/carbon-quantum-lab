"""CQL educational reference checks, 2026-12-12.
Standard-library Python only. Not a device simulation or laboratory measurement.
Run: python academic_checks.py --self-test
Run: python academic_checks.py --case all
"""
import argparse
import json
import math

def positive(x, name):
    x = float(x)
    if not math.isfinite(x) or x <= 0:
        raise ValueError(name + " must be finite and positive")
    return x

def check(case, p=None):
    p = {} if p is None else p
    if case == "decision":
        e = positive(p.get("error", 1e-4), "error")
        a = positive(p.get("alpha", .05), "alpha")
        k = int(p.get("classes", 1))
        if not 0 < e < 1 or not 0 < a < 1 or not 1 <= k <= 1000:
            raise ValueError("error and alpha must be in (0,1); classes 1..1000")
        n = math.ceil(math.log(a/k)/math.log1p(-e))
        return {"case":case,"zero_failure_trials_per_class":n,"total_trials":n*k,
                "upper_error_bound_per_class":-math.expm1(math.log(a/k)/n),
                "assumptions":"Independent representative decisions, fixed protocol, zero failures; Bonferroni across classes. Not coherence."}
    if case == "dipole":
        r = positive(p.get("distance_nm", 7.5), "distance")
        theta = float(p.get("angle_deg", 0))
        if not math.isfinite(theta) or not 0 <= theta <= 180:
            raise ValueError("angle must be in [0,180]")
        j = 52.07*(1-3*math.cos(math.radians(theta))**2)/r**3
        return {"case":case,"Jzz_kHz":1000*j,"abs_Jzz_kHz":abs(1000*j),
                "assumptions":"Parallel-axis point dipoles, secular limit, g approximately 2; not the mixed-axis C7-1 geometry."}
    if case == "coherence":
        t = float(p.get("time_us",30))
        T = positive(p.get("T2_us",1000),"T2")
        exponent = positive(p.get("exponent",1),"exponent")
        if not math.isfinite(t) or t < 0: raise ValueError("time must be nonnegative")
        return {"case":case,"envelope":math.exp(-(t/T)**exponent),
                "assumptions":"Phenomenological decay envelope; not gate fidelity, readout fidelity or a measured T2."}
    if case == "capacitor":
        area = positive(p.get("area_um2",1),"area")*1e-12
        gap = positive(p.get("gap_nm",50),"gap")*1e-9
        er = positive(p.get("epsilon_r",5.7),"epsilon_r")
        f = positive(p.get("frequency_MHz",100),"frequency")*1e6
        v = positive(p.get("voltage_mV",10),"voltage")*1e-3
        c = 8.8541878128e-12*er*area/gap
        return {"case":case,"capacitance_fF":c*1e15,"peak_displacement_nA":2*math.pi*f*c*v*1e9,
                "reactance_kohm":1/(2*math.pi*f*c)/1e3,
                "assumptions":"Ideal single parallel-plate gap; no parasitics, leakage or measured quantum capacitance."}
    if case == "nuclear":
        # Illustrative neutral atomic masses in u, not a new AME2026 dataset.
        parent = positive(p.get("parent_u",2.01410177812),"parent")
        daughter = positive(p.get("daughter_u",1.00782503223),"daughter")
        neutron = positive(p.get("neutron_u",1.00866491595),"neutron")
        return {"case":case,"Sn_MeV":(daughter+neutron-parent)*931.49410242,
                "assumptions":"Ground-state one-neutron separation, neutral atomic masses at same Z; example deuterium. No covariance or AME2026 migration."}
    raise ValueError("Unknown case")

CASES=("decision","dipole","coherence","capacitor","nuclear")

def self_test():
    assert check("decision")["zero_failure_trials_per_class"] == 29956
    assert check("decision",{"classes":4})["zero_failure_trials_per_class"] == 43819
    assert math.isclose(check("dipole")["abs_Jzz_kHz"],246.85037037037036,rel_tol=1e-12)
    assert abs(check("dipole",{"angle_deg":math.degrees(math.acos(1/math.sqrt(3)))})["Jzz_kHz"]) < 1e-10
    assert math.isclose(check("coherence")["envelope"],math.exp(-.03))
    assert math.isclose(check("capacitor")["capacitance_fF"],1.0093774106592,rel_tol=1e-12)
    assert 2.224 < check("nuclear")["Sn_MeV"] < 2.225
    for case,params in [("decision",{"error":0}),("dipole",{"distance_nm":0}),("coherence",{"T2_us":0}),("capacitor",{"gap_nm":0}),("nuclear",{"parent_u":0})]:
        try: check(case,params)
        except ValueError: continue
        raise AssertionError("invalid input accepted: "+case)
    return {"status":"PASS","checks":12}

if __name__ == "__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--case",choices=CASES+("all",),default="all")
    ap.add_argument("--params",default="{}")
    args=ap.parse_args()
    result=self_test() if args.self_test else [check(c) for c in CASES] if args.case=="all" else check(args.case,json.loads(args.params))
    print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
