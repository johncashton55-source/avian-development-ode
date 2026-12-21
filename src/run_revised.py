"""
Every number quoted in the manuscript, from the parameter sets of
model_revised.py. Writes results.json to the folder given (default: here).

Run:  python src/run_revised.py [folder]
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import model_revised as mr
from empirical import fit_all_fig3, fit_janoschek, janoschek_inflection
from model import BY_KEY
import model as base

MASS_RATIO = 1.69 / 1.85


def solve(sp, margin=None):
    """Shortfall reproducing the observed mass ratio, and its predictions."""
    f = lambda x: mr.brood_experiment(sp, x, margin)["mass_ratio"] - MASS_RATIO
    x = brentq(f, 0.005, 0.60, xtol=1e-4)
    return dict(mr.brood_experiment(sp, x, margin), shortfall=x)


def brood(job):
    name, fat, delivery, margin, order = job
    sp = mr.swallow(fat, delivery)
    if order == "pro rata":
        sp = replace(sp, order=())
    return name, solve(sp, margin)


def janoschek_model(_):
    """The function fitted to model output sampled at the observed ages."""
    emp, out = fit_all_fig3(), {}
    r = mr.simulate(mr.SWALLOW)
    for var, key in (("mass", "M"), ("wing", "wing_mm")):
        e = emp[f"{var}_reduced"]
        y = np.interp(e["t"], r["t"], r[key]) / r[key].max()
        p, _, r2 = fit_janoschek(e["t"], y, A_guess=1.0)
        out[var] = dict(model=p[3], infl=janoschek_inflection(p[2], p[3]),
                        r2=r2, obs=e["delta"], obs_infl=e["inflection"])
    return "janoschek", out


def species(_):
    out = {}
    for sp in mr.SPECIES:
        r = mr.simulate(sp)
        M, i = r["M"], int(r["M"].argmax())
        k = int(r["E_req"].argmax())
        out[sp.key] = dict(peak=M[i], day=r["t"][i], fledge=M[-1],
                           over=100 * (M[i] / M[-1] - 1),
                           fat_peak=100 * r["F"][i] / M[i],
                           fat_fledge=100 * r["F"][-1] / M[-1],
                           fat_max=100 * (r["F"] / M).max(),
                           chord=r["wing_mm"][-1], need=r["E_req"][k],
                           need_day=r["t"][k], intake=r["I_assim"].max(),
                           maint=r["C_maint"][-1], lean=r["L"][-1])
    return "species", out


def fast(_):
    dm, dw = mr.deprivation(mr.SWALLOW)
    g, tot = mr.digesta_loss(mr.SWALLOW)
    cm, cw = mr.deprivation(mr.swallow(0.08, "constant"))
    return "fast", dict(dm=dm, dw=dw, digesta=g, total=tot, dm_const=cm)


def norm(sp):
    """Reaction norm on a grid of total food shortfall."""
    x = np.linspace(0, 0.45, 46)
    a = mr.simulate(sp)
    rows = [mr.simulate(sp, mr.shortfall(v)) for v in x]
    dM = [100 * (r["M"].max() / a["M"].max() - 1) for r in rows]
    dW = [100 * (r["wing_mm"][-1] / a["wing_mm"][-1] - 1) for r in rows]
    return "norm_" + sp.key, dict(x=list(x), dM=dM, dW=dW)


def same_cut(x):
    return "same", {sp.key: mr.brood_experiment(sp, x) for sp in mr.SPECIES}


def call(job):
    return globals()[job[0]](job[1])


def main():
    B = [("reference", .08, "tracking", None, ""),
         ("fat 5%", .05, "tracking", None, ""),
         ("fat 11%", .11, "tracking", None, ""),
         ("margin 0%", .08, "tracking", 0.0, ""),
         ("margin 25%", .08, "tracking", 0.25, ""),
         ("constant delivery", .08, "constant", None, ""),
         ("constant delivery, fat 5%", .05, "constant", None, ""),
         ("constant delivery, fat 11%", .11, "constant", None, ""),
         ("pro rata", .08, "tracking", None, "pro rata")]
    jobs = [("brood", b) for b in B]
    jobs += [("janoschek_model", 0), ("species", 0), ("fast", 0)]
    jobs += [("norm", sp) for sp in
             [*mr.SPECIES, mr.swallow(0.08, "constant")]]
    with ProcessPoolExecutor(8) as pool:
        res = list(pool.map(call, jobs))
    out = {"brood": dict(res[:len(B)]), **dict(res[len(B):])}
    out.update([same_cut(out["brood"]["reference"]["shortfall"])])
    folder = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(
        os.path.abspath(__file__))
    with open(os.path.join(folder, "results.json"), "w") as f:
        json.dump(out, f, indent=1, default=float)

    for k, v in out["brood"].items():
        print(f"{k:<28}shortfall {v['shortfall']:.3f}  wing "
              f"{v['wing_ratio']:.3f}  peak {v['peak_ratio']:.3f}  chord "
              f"{v['chord_ratio']:.3f}  rates {v['mass_reduced']:.2f} "
              f"{v['wing_reduced']:.2f}")
    for k in ("janoschek", "species", "fast", "same"):
        print(k)
        for a, b in out[k].items():
            print("  ", a, {c: round(float(d), 3) for c, d in b.items()}
                  if isinstance(b, dict) else round(float(b), 3))
    for k in [k for k in out if k.startswith("norm_")]:
        v = out[k]
        print(k, " ".join(f"{100*x:.0f}:{m:.0f}/{w:.0f}" for x, m, w in
                          list(zip(v["x"], v["dM"], v["dW"]))[::5]))


if __name__ == "__main__":
    main()
