"""
Fit the recalibrated swallow of model_revised.py.

Targets: mass and wing chord of nestlings in two studies, weighted equally.
Tarburton (1993): mass curve scaled so that its peak equals the peak mass of
reduced broods, and wing curve in mm. Ashton & Armstrong (2002, Fig. 3): mass
and wing curves of the reduced broods. Fat is fixed by the Barn Swallow proxy,
not fitted.
Maintenance of the whole chick at fledging is held at its original value.
Neither the enlarged broods nor the food-deprivation result is used.

Run:  python src/fit_swallow.py
"""
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq, least_squares

import model as base
import model_revised as mr
from empirical import FIG3_MASS_REDUCED, FIG3_WING_REDUCED

OLD = base.SWALLOW
WING_DAY, WING_REL = FIG3_WING_REDUCED      # relative to maximum chord
MASS_DAY, MASS_REL = FIG3_MASS_REDUCED      # relative to peak mass
# Share of core-soma wet mass lost as water by fledging. The mass curve fixes
# the size of the loss only jointly with S_inf, so it is set, not fitted. Water
# in the fat-free body of the Barn Swallow falls from 78.7% on day 9 to 70.3%
# on day 19 (Ricklefs 1968, Table 1), which removes 28% of fat-free wet mass.
# Core soma is about four fifths of lean mass, so it must lose 35%.
WATER_LOST = 0.35
CHORD = 90.5                            # mm, Tarburton (1993)
C_FLEDGE = float(base.simulate(OLD)["C_maint"][-1])


def base_run(sp, n):
    """Constant, ample delivery: key "fit" has no supply schedule."""
    return mr.simulate(sp, n=n)


def build(p, fat):
    r_w, t_w, S_inf, r_S, r_D, tw, s = p
    om = WATER_LOST * (1.0 + np.exp(-s * (OLD.T_fledge - tw)))
    sp = replace(OLD, key="fit", r_W_sched=r_w, t_mid_W=t_w, S_inf=S_inf, r_S=r_S,
                 r_D=r_D, delta_max=0.0, wing_fledge=90.5, wing_hatch=5.0,
                 beta_wing=1.0)
    mr.WATER["fit"] = (om, tw, s)
    L = 3.3 + sp.D_inf + S_inf
    sp = replace(sp, m0=(C_FLEDGE - sp.m_D * sp.D_inf) / L ** sp.alpha)
    # fat ceiling giving the required fat share at peak mass
    def gap(Finf):
        r = base_run(replace(sp, F_inf=Finf), 300)
        i = int(np.argmax(r["M"]))
        return r["F"][i] / r["M"][i] - fat
    sp = replace(sp, F_inf=brentq(gap, 0.2, 6.0, xtol=1e-3))
    return replace(sp, W_ref=float(base_run(sp, 300)["W"][-1]))


def resid(p, fat):
    r = base_run(build(p, fat), 600)
    k = mr.PEAK_REDUCED / mr.TARB_MASS.max()
    m = np.interp(mr.TARB_DAY, r["t"], r["M"]) - k * mr.TARB_MASS
    w = np.interp(mr.TARB_DAY, r["t"], r["wing_mm"]) - mr.TARB_WING
    v = (np.interp(WING_DAY, r["t"], r["wing_mm"] / r["wing_mm"][-1])
         - WING_REL) * CHORD
    even = np.sqrt(len(w) / len(v))
    u = np.interp(MASS_DAY, r["t"], r["M"]) - MASS_REL * mr.PEAK_REDUCED
    level = np.sqrt(len(m) / len(u))
    return np.concatenate([m / 0.5, level * u / 0.5, w / 2.0, even * v / 2.0,
                           [(r["M"].max() - mr.PEAK_REDUCED) / 0.1]])


def fit(fat):
    p0 = [0.20, 15.5, 13.5, 0.42, 0.50, 19.0, 0.45]
    lo = [0.10, 10.0, 9.0, 0.2, 0.3, 14.0, 0.2]
    hi = [0.40, 22.0, 18.0, 0.8, 0.9, 24.0, 2.0]
    s = least_squares(resid, p0, bounds=(lo, hi), args=(fat,), max_nfev=25,
                      x_scale=[.05, 2, 2, .1, .1, 2, .3], diff_step=1e-3)
    return s, build(s.x, fat), mr.WATER["fit"]


def report(fat):
    s, sp, water = fit(fat)
    return fat, s.cost, sp, water


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as pool:
        for fat, cost, sp, water in pool.map(report, (0.05, 0.08, 0.11)):
            mr.WATER["fit"] = water
            r = base_run(sp, 1200)
            i = int(r["M"].argmax())
            print(f"    {fat}: (dict(" + ", ".join(
                f"{k}={getattr(sp, k):.4f}" for k in
                ("r_W_sched", "t_mid_W", "r_D", "S_inf", "r_S", "F_inf",
                 "m0", "W_ref")) + "),")
            print("           (" + ", ".join(f"{v:.4f}" for v in water)
                  + ")),")
            print(f"    # cost {cost:.2f}; peak {r['M'][i]:.2f} g on day "
                  f"{r['t'][i]:.1f}; day 22 {r['M'][-1]:.2f} g; fat at peak "
                  f"{r['F'][i] / r['M'][i]:.3f}; least net energy "
                  f"{r['E_net'].min():.1f} kJ/d")
            err = np.interp(mr.TARB_DAY, r["t"], r["wing_mm"]) - mr.TARB_WING
            print(f"    # wing r.m.s. error {np.sqrt(np.mean(err**2)):.2f} mm")
