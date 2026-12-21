"""
Refit the storm-petrel, swift and blackbird to measured nestling mass and fat.

Targets
-------
Storm-petrel and swift: peak mass, age at peak as a fraction of the nestling
period, and fledging mass, from Ricklefs (1968, Table 2). The set in model.py
used 43 g as the peak mass of the Common Swift, but that is its fledging mass.
Lean mass at fledging is fixed by assuming 10% fat then, because no measured
value was found. Peak fat is not a target: it follows from the masses.
Blackbird: 1.9% fat near fledging and 70 g on leaving the nest (Bilby &
Widdowson 1971).

Allocation rules, wing timetables and nestling periods are not changed. The
petrel's peak energy requirement is held at the 105 kJ/d of Ashton (2000).

Run:  python src/fit_archetypes.py
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.optimize import least_squares

import model as base

FAT_FLEDGE = 0.10
#        peak (g), age at peak / nestling period, fledging mass (g)
TARGET = {"petrel": (74.8, 50.0 / 70.0, 48.6),
          "swift": (50.0, 27.0 / 40.0, 43.0)}


def build(sp, p):
    m_meal, F_inf, delta, t_rec, S_inf, m0 = p
    sp = replace(sp, m_meal=m_meal, F_inf=F_inf, delta_max=delta, t_rec=t_rec,
                 S_inf=S_inf, m0=m0)
    return replace(sp, W_ref=float(base.simulate(sp, n=300)["W"][-1]))


def resid(p, sp):
    q = build(sp, p)
    r = base.simulate(q, n=600)
    peak, when, fledge = TARGET[sp.key]
    i = int(r["M"].argmax())
    e = [(r["M"][i] - peak) / 0.3, (r["M"][-1] - fledge) / 0.3,
         (r["t"][i] / sp.T_fledge - when) / 0.02,
         (r["F"][-1] / r["M"][-1] - FAT_FLEDGE) / 0.01,
         (p[5] / sp.m0 - 1.0) / 0.10,          # weak: stay near original m0
         (r["W"][-1] / sp.W_ref - 1.0) / 0.03]
    if sp.key == "petrel":
        e.append((r["E_req"].max() - 105.0) / 3.0)
    return np.array(e)


def fit(key):
    sp = base.BY_KEY[key]
    if key == "blackbird":
        def f(p):
            q = replace(sp, F_inf=p[0], S_inf=p[1])
            q = replace(q, W_ref=float(base.simulate(q, n=300)["W"][-1]))
            r = base.simulate(q, n=600)
            return [(r["F"][-1] / r["M"][-1] - 0.019) / 0.001,
                    (r["M"].max() - 70.0) / 0.3]
        s = least_squares(f, [2.0, 47.5], bounds=([0.3, 35], [4.5, 60]),
                          diff_step=1e-3, max_nfev=20)
        q = replace(sp, F_inf=s.x[0], S_inf=s.x[1])
        q = replace(q, W_ref=float(base.simulate(q, n=300)["W"][-1]))
        return key, s.cost, q
    x0 = np.array([sp.m_meal * 1.15, sp.F_inf * 1.5, sp.delta_max,
                   sp.t_rec, sp.S_inf * 1.2, sp.m0])
    lo = x0 * [0.6, 0.4, 0.2, 0.7, 0.6, 0.5]
    hi = x0 * [2.0, 3.0, 5.0, 1.3, 1.8, 1.6]
    s = least_squares(resid, x0, bounds=(lo, hi), args=(sp,), x_scale=x0,
                      diff_step=1e-3, max_nfev=30)
    return key, s.cost, build(sp, s.x)


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        for key, cost, q in pool.map(fit, ("petrel", "swift", "blackbird")):
            o = base.BY_KEY[key]
            print(f"{key.upper()} = replace(base.{key.upper()}, " + ", ".join(
                f"{k}={getattr(q, k):.4f}" for k in
                ("m_meal", "F_inf", "delta_max", "t_rec", "S_inf", "m0",
                 "W_ref") if getattr(q, k) != getattr(o, k)) + ")")
            r = base.simulate(q)
            i = int(r["M"].argmax())
            j = int((r["F"] / r["M"]).argmax())
            print(f"# cost {cost:.2f}; peak {r['M'][i]:.1f} g on day "
                  f"{r['t'][i]:.1f}; fledging {r['M'][-1]:.1f} g; fat at peak "
                  f"mass {r['F'][i] / r['M'][i]:.3f}, highest "
                  f"{r['F'][j] / r['M'][j]:.3f}, at fledging "
                  f"{r['F'][-1] / r['M'][-1]:.3f}; requirement "
                  f"{r['E_req'].max():.0f} kJ/d; chord {r['wing_mm'][-1]:.0f}"
                  f" mm; W {r['W'][-1]:.2f} (was {o.W_ref:.2f})")
