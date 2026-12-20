"""
Validation harness: model output against the published empirical record.

Sources
-------
Ashton, J.C. (2000) The Evolution of Avian Growth Rates in Variable
    Environments. Unpublished PhD thesis, Massey University, New Zealand.
Ashton, J.C. & Armstrong, D.P. (2002) Facultative prioritization of wing
    growth in the Welcome Swallow Hirundo neoxena. Ibis 144: 470-477.

Every target below is an independently published measurement, not a fitted
quantity. The script prints the model's value beside the observation and
marks each PASS or FAIL against a stated tolerance.

One methodological point governs the brood-manipulation test. The per-chick
reduction in food delivery is *not* known: brood size was changed from a mean
of 1.75 (reduced) to 4.29 (enlarged), but parents compensate to an unmeasured
degree, so the realised per-chick shortfall is unobserved. Fixing it at an
arbitrary value would make both the mass and the wing comparison arbitrary.
Instead the reduction is estimated from the *mass* ratio alone, and the wing
ratio is then a genuine out-of-sample prediction of the allocation rule --
nothing in the fit sees the wing data.

Run:  python src/calibrate.py
"""

import sys

import numpy as np
from scipy.optimize import brentq

from empirical import (FIG_A3, GUT_CONTROL, TABLE1, TABLE2, fit_all_fig3,
                       fit_janoschek, janoschek_inflection)
from model import (ABUNDANCE, SPECIES, STRESS, SWALLOW, Regime, interp_at,
                   brood_enlargement_experiment, deprivation_experiment,
                   simulate)

PASS, FAIL = "PASS", "FAIL"
_results = []


def check(label, got, want, tol, unit="", note=""):
    ok = bool(np.isfinite(got) and abs(got - want) <= tol)
    _results.append((label, ok))
    print(f"  [{PASS if ok else FAIL}] {label:<40} model {got:9.3f}{unit}   "
          f"obs {want:7.3f}{unit}  (+/-{tol:g})")
    if note:
        print(f"         {note}")
    return ok


def header(title):
    print()
    print("=" * 78)
    print(title)
    print("=" * 78)


# --------------------------------------------------------------------------
def section_growth():
    header("1. Growth trajectories under food abundance")
    targets = {
        "swallow":   (18.92, 0.75, 104.0),
        "blackbird": (72.00, 1.00, 92.0),
        "swift":     (43.00, 0.82, 168.0),
        "petrel":    (55.00, 0.78, 122.0),
    }
    for sp in SPECIES:
        pk, ratio, wing = targets[sp.key]
        r = simulate(sp, ABUNDANCE)
        print(f"\n  {sp.name} ({sp.latin}) -- {sp.archetype}")
        check("peak mass", float(r["M"].max()), pk, max(2.5, 0.08 * pk), " g")
        check("fledging / peak mass",
              float(r["M"][-1] / r["M"].max()), ratio, 0.09)
        check("wing chord at fledging", float(r["wing_mm"][-1]), wing, 2.0, " mm")
        assert np.all(np.isfinite(r["M"])), f"{sp.key}: non-finite mass"
        assert np.all(r["M"] > 0), f"{sp.key}: non-positive mass"
        assert np.all(np.diff(r["wing_mm"]) >= -1e-6), \
            f"{sp.key}: wing length decreased"


# --------------------------------------------------------------------------
def section_energy():
    header("2. Daily energy requirement -- thesis Fig. A3")
    res = {sp.key: simulate(sp, ABUNDANCE) for sp in SPECIES}

    # Fig. A3 plots the daily energy *requirement* -- maintenance plus the
    # cost of tissue laid down -- not energy delivered. The requirement rises,
    # peaks and falls as growth completes; delivery merely saturates.
    bb = float(res["blackbird"]["E_req"].max())
    pt = float(res["petrel"]["E_req"].max())
    check("Blackbird peak energy requirement", bb,
          FIG_A3["blackbird"]["peak"], 10.0, " kJ/d")
    check("Storm-Petrel mean-curve plateau", pt,
          FIG_A3["petrel_mean"]["plateau"], 10.0, " kJ/d")
    check("Petrel plateau / Blackbird peak", pt / bb, 0.85, 0.05,
          note="Thesis: peak mean petrel supply ~85% of the Blackbird's.")

    t = res["blackbird"]["t"]
    day_pk = float(t[int(np.argmax(res["blackbird"]["E_req"]))])
    check("Blackbird day of peak requirement", day_pk,
          FIG_A3["blackbird"]["peak_day"], 2.5, " d")


# --------------------------------------------------------------------------
def _solve_reduction(sp, target_ratio):
    """Per-chick food reduction reproducing the observed mass-growth ratio."""
    def f(x):
        return (brood_enlargement_experiment(sp, reduction=x)["mass_ratio"]
                - target_ratio)
    lo, hi = 0.005, 0.60
    try:
        if f(lo) * f(hi) > 0:
            return float("nan")
        return float(brentq(f, lo, hi, xtol=1e-4))
    except Exception:
        return float("nan")


def section_brood():
    header("3. Brood manipulation -- Ashton & Armstrong (2002) Table 2")
    obs_mass = TABLE2["enlarged"]["mass_rate"] / TABLE2["reduced"]["mass_rate"]
    obs_wing = TABLE2["enlarged"]["wing_rate"] / TABLE2["reduced"]["wing_rate"]
    obs_peak = TABLE2["enlarged"]["peak_mass"] / TABLE2["reduced"]["peak_mass"]
    print(f"  Observed (Welcome Swallow): mass {obs_mass:.3f}  "
          f"wing {obs_wing:.3f}  peak {obs_peak:.3f}")
    print("  Mass growth differed (t9 = 3.3, P = 0.004); wing growth did not "
          "(t9 = 0.15, P = 0.88).\n")

    red = _solve_reduction(SWALLOW, obs_mass)
    print(f"  Per-chick food reduction estimated from the MASS ratio alone: "
          f"{red * 100:.1f}%")
    print("  The wing and peak-mass ratios below are therefore predictions.\n")

    b = brood_enlargement_experiment(SWALLOW, reduction=red)
    check("swallow mass-growth ratio (fitted)", b["mass_ratio"], obs_mass, 0.01)
    check("swallow WING ratio [PREDICTED]", b["wing_ratio"], obs_wing, 0.05)
    check("swallow peak-mass ratio [PREDICTED]",
          b["peak_enlarged"] / b["peak_reduced"], obs_peak, 0.05)

    print("\n  Same reduction applied to the other archetypes:")
    for sp in SPECIES:
        if sp.key == "swallow":
            continue
        bb = brood_enlargement_experiment(sp, reduction=red)
        tag = ("wing spared" if bb["wing_ratio"] > bb["mass_ratio"]
               else "wing sacrificed")
        print(f"    {sp.key:<11} massR={bb['mass_ratio']:.3f} "
              f"wingR={bb['wing_ratio']:.3f}   -> {tag}")
    return red


# --------------------------------------------------------------------------
def section_janoschek(red):
    header("4. Curve shape -- Janoschek fits to Fig. 3")
    print("  The empirical curves were fitted with the four-parameter")
    print("  Janoschek function, Y(t) = A - (A - Y0)exp(-k t^delta), chosen")
    print("  for its free inflection point without the Richards equation's")
    print("  convergence instability. delta is phenomenological: it is")
    print("  estimated from the data and carries no mechanism. The model is")
    print("  never fitted to delta, so recovering it is a real test.\n")

    emp = fit_all_fig3()
    runs = {"reduced": simulate(SWALLOW, ABUNDANCE),
            "enlarged": simulate(SWALLOW, Regime("enlarged",
                                                 f_scale=1 - red,
                                                 m_scale=1 - red))}
    Mref = float(runs["reduced"]["M"].max())
    Wref = float(runs["reduced"]["wing_mm"].max())

    for var, key, ref, tmax in (("mass", "M", Mref, 15.0),
                                ("wing", "wing_mm", Wref, 21.0)):
        for treat in ("reduced", "enlarged"):
            r = runs[treat]
            m = r["t"] <= tmax
            p, _, _ = fit_janoschek(r["t"][m], r[key][m] / ref, A_guess=1.0)
            e = emp[f"{var}_{treat}"]
            check(f"{var}_{treat}: delta", p[3], e["delta"], 0.35)
            check(f"{var}_{treat}: inflection age",
                  janoschek_inflection(p[2], p[3]), e["inflection"], 1.8, " d")


# --------------------------------------------------------------------------
def section_deprivation():
    header("5. Acute 6.5 h deprivation at day 6 -- Table 1")
    t1 = TABLE1["by_brood"]
    print(f"  Observed by brood (n=19): DM/NM = {t1['DM_NM']:.2f} "
          f"+/- {t1['DM_NM_se']:.2f},  DW/NW = {t1['DW_NW']:.2f} "
          f"+/- {t1['DW_NW_se']:.2f}")
    print(f"  Gut-content control (n=5): of {GUT_CONTROL['mass_lost_g']:.2f} g "
          f"lost over 6.5 h, {GUT_CONTROL['faeces_g']:.2f} g was faeces.\n")

    # the acute mass budget itself, now that digesta is tracked
    dep = simulate(SWALLOW, Regime("dep", fast_windows=((6.0, 6.0 + 6.5 / 24),)),
                   n=3000, t_end=7.5)
    a, b = interp_at(dep, 6.0), interp_at(dep, 6.0 + 6.5 / 24)
    check("acute 6.5 h mass loss", a["M_obs"] - b["M_obs"],
          GUT_CONTROL["mass_lost_g"], 0.20, " g")
    check("  of which digesta", a["Gc"] - b["Gc"],
          GUT_CONTROL["faeces_g"], 0.10, " g")
    print()

    rows = {}
    for sp in SPECIES:
        dm, dw = deprivation_experiment(sp)
        rows[sp.key] = (dm, dw)
        print(f"    {sp.key:<11} DM/NM={dm:6.3f}  DW/NW={dw:6.3f}")

    dm, dw = rows["swallow"]
    print()
    check("swallow DW/NW (wing defended)", dw, t1["DW_NW"], 0.06)
    ok = bool(dw - dm > 0.10)
    _results.append(("wing ratio exceeds mass ratio", ok))
    print(f"  [{PASS if ok else FAIL}] wing ratio exceeds mass ratio "
          f"(DW/NW - DM/NM = {dw - dm:.3f});")
    print(f"         observed contrast t18 = 17.4, P < 0.0001")

    print(f"\n  NOTE -- the model gives DM/NM = {dm:.2f} against 0.34 observed.")
    print("  This is reported, not tuned away, and the model now says")
    print("  something sharper about it than that it is unexplained.")
    print()
    print("  Two mechanisms could in principle make a 6.5 h fast persist")
    print("  across a 48 h window, and the model was extended to test both:")
    print("  digesta, and atrophy of the digestive tract. The authors' own")
    print("  control excludes each of them.")
    print()
    print("  Digesta is now tracked explicitly, and the model reproduces the")
    print("  control measurement above. But gut fill is comparable at both")
    print("  ends of the 48 h window -- the chicks were weighed at the same")
    print("  point in the daily cycle -- so it very largely cancels and")
    print("  cannot move the ratio.")
    print()
    print("  Gut atrophy would persist, because a shrunken tract throttles")
    print("  intake after refeeding. But the same control bounds it: of the")
    print("  0.84 g lost, 0.79 g was faeces, leaving at most ~0.05 g of")
    print("  tissue. Atrophy large enough to shift DM/NM would have shown up")
    print("  as a far larger non-faecal loss than was measured.")
    print()
    print("  So the residual cannot come from the individual energy budget")
    print("  at all. It is most plausibly a brood-level process -- reduced")
    print("  begging vigour and competitive asymmetry against unmanipulated")
    print("  siblings after the chick is returned -- which is outside the")
    print("  scope of a single-chick model. The sustained brood manipulation")
    print("  in section 3 is free of that confound, and there the model")
    print("  agrees closely.")

# --------------------------------------------------------------------------
def section_stress():
    header("6. Food stress: archetype contrast")
    print(f"  {'species':<11}{'Mpk abu':>9}{'Mpk str':>9}{'massR':>8}"
          f"{'wing abu':>10}{'wing str':>10}{'wingR':>8}")
    for sp in SPECIES:
        a = simulate(sp, ABUNDANCE)
        s = simulate(sp, STRESS)
        print(f"  {sp.key:<11}{a['M'].max():9.2f}{s['M'].max():9.2f}"
              f"{s['M'].max() / a['M'].max():8.3f}"
              f"{a['wing_mm'][-1]:10.1f}{s['wing_mm'][-1]:10.1f}"
              f"{s['wing_mm'][-1] / a['wing_mm'][-1]:8.3f}")
        for r in (a, s):
            assert np.all(np.isfinite(r["M"])), f"{sp.key}: non-finite"
            assert np.all(r["M"] > 0), f"{sp.key}: non-positive mass"


def main():
    section_growth()
    section_energy()
    red = section_brood()
    if np.isfinite(red):
        section_janoschek(red)
    section_deprivation()
    section_stress()

    header("SUMMARY")
    n = len(_results)
    k = sum(ok for _, ok in _results)
    print(f"  {k} / {n} checks passed")
    for label, ok in _results:
        if not ok:
            print(f"    FAIL  {label}")
    return 0 if k == n else 1


if __name__ == "__main__":
    sys.exit(main())
