"""
Emit the manuscript's LaTeX tables directly from the model and the
validation run, so that no number in the paper is transcribed by hand.

Writes:
  paper/table_parameters.tex   species parameter set
  paper/table_validation.tex   model against the published record

Run:  python src/make_tables.py
"""

import os

import numpy as np

from empirical import TABLE1, TABLE2, fit_all_fig3, fit_janoschek, \
    janoschek_inflection
from model import (ABUNDANCE, SPECIES, STRESS, SWALLOW, Regime, interp_at,
                   brood_enlargement_experiment, deprivation_experiment,
                   simulate)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
PAPER = os.path.join(ROOT, "paper")


def esc(s):
    return s.replace("&", r"\&")


def parameters_table():
    rows = [
        ("Asymptotic wing mass", "W_\\infty", "g", "W_inf", 2),
        ("Asymptotic gut mass", "D_\\infty", "g", "D_inf", 2),
        ("Asymptotic somatic mass", "S_\\infty", "g", "S_inf", 2),
        ("Asymptotic fat mass", "F_\\infty", "g", "F_inf", 2),
        ("Wing schedule rate", "r_W", "d$^{-1}$", "r_W_sched", 3),
        ("Wing schedule midpoint", "t_W", "d", "t_mid_W", 1),
        ("Gut growth rate", "r_D", "d$^{-1}$", "r_D", 3),
        ("Somatic growth rate", "r_S", "d$^{-1}$", "r_S", 3),
        ("Lipogenic rate", "r_F", "d$^{-1}$", "r_F", 3),
        ("Meal frequency", "f_{\\mathrm{meal}}", "d$^{-1}$", "f_meal", 1),
        ("Meal size", "m_{\\mathrm{meal}}", "g", "m_meal", 3),
        ("Diet energy density", "q_{\\mathrm{diet}}", "kJ g$^{-1}$", "q_diet", 2),
        ("Assimilation efficiency", "a", "--", "a_assim", 2),
        ("Gut throughput", "\\kappa_D", "kJ g$^{-1}$ d$^{-1}$", "kappa_D", 1),
        ("Per-meal gut limit", "c_{\\mathrm{gut}}", "--", "c_gut", 2),
        ("Gut atrophy rate", "k_{\\mathrm{atr}}", "d$^{-1}$", "k_atrophy", 3),
        ("Digesta retention", "\\tau_{\\mathrm{gut}}", "d", "tau_gut", 3),
        ("Maintenance coefficient", "m_0", "kJ g$^{-\\alpha}$ d$^{-1}$", "m0", 2),
        ("Maturation at hatching", "\\mu_0", "--", "mu0", 2),
        ("Torpor depth", "\\tau", "--", "tau_torpor", 2),
        ("Fat-routing fraction", "\\theta_0", "--", "theta0", 2),
        ("Recession rate", "\\delta_{\\max}", "d$^{-1}$", "delta_max", 3),
        ("Recession midpoint", "t_{\\mathrm{rec}}", "d", "t_rec", 1),
        ("Nestling period", "T_{\\mathrm{fledge}}", "d", "T_fledge", 0),
    ]
    out = [r"\begin{tabular}{llcrrrr}", r"\hline",
           r"Parameter & Symbol & Unit & Petrel & Swift & Swallow & "
           r"Blackbird \\", r"\hline"]
    order = ["petrel", "swift", "swallow", "blackbird"]
    bykey = {sp.key: sp for sp in SPECIES}
    for label, sym, unit, attr, dp in rows:
        vals = " & ".join(f"{getattr(bykey[k], attr):.{dp}f}" for k in order)
        out.append(f"{label} & ${sym}$ & {unit} & {vals} \\\\")
    out.append(r"\hline")
    pol = " & ".join(bykey[k].policy.replace("_", "-") for k in order)
    out.append(f"Allocation policy & -- & -- & {pol} \\\\")
    dfn = " & ".join(("\\{" + ",".join(bykey[k].defend) + "\\}")
                     if bykey[k].defend else "$\\emptyset$" for k in order)
    out.append(f"Defended set & $\\mathcal{{P}}$ & -- & {dfn} \\\\")
    out.append(r"\hline")
    out.append(r"\end{tabular}")
    return "\n".join(out)


def validation_table():
    red = 0.154
    b = brood_enlargement_experiment(SWALLOW, reduction=red)
    emp = fit_all_fig3()
    runs = {"reduced": simulate(SWALLOW, ABUNDANCE),
            "enlarged": simulate(SWALLOW,
                                 Regime("e", f_scale=1 - red, m_scale=1 - red))}
    Mref = float(runs["reduced"]["M"].max())
    Wref = float(runs["reduced"]["wing_mm"].max())

    def shape(var, key, ref, tmax):
        r = runs["reduced"]
        m = r["t"] <= tmax
        p, _, _ = fit_janoschek(r["t"][m], r[key][m] / ref, A_guess=1.0)
        return p[3], janoschek_inflection(p[2], p[3])

    d_mass, i_mass = shape("mass", "M", Mref, 15.0)
    d_wing, i_wing = shape("wing", "wing_mm", Wref, 21.0)

    res = {sp.key: simulate(sp, ABUNDANCE) for sp in SPECIES}
    dm, dw = deprivation_experiment(SWALLOW)
    dep = simulate(SWALLOW, Regime("dep", fast_windows=((6.0, 6.0 + 6.5 / 24),)),
                   n=3000, t_end=7.5)
    aa, bb = interp_at(dep, 6.0), interp_at(dep, 6.0 + 6.5 / 24)

    rows = [
        ("Peak mass, Welcome Swallow (g)", res["swallow"]["M"].max(), 18.92,
         "Ibis Table 2"),
        ("Fledging / peak mass, swallow",
         res["swallow"]["M"][-1] / res["swallow"]["M"].max(), 0.75,
         "Ibis; thesis"),
        ("Wing chord at fledging, swallow (mm)",
         res["swallow"]["wing_mm"][-1], 104.0, "Species account"),
        ("Peak energy requirement, Blackbird (kJ\\,d$^{-1}$)",
         res["blackbird"]["E_req"].max(), 120.0, "Thesis Fig.~A3"),
        ("Day of peak requirement, Blackbird",
         float(res["blackbird"]["t"][int(np.argmax(res["blackbird"]["E_req"]))]),
         11.0, "Thesis Fig.~A3"),
        ("Petrel plateau / Blackbird peak",
         res["petrel"]["E_req"].max() / res["blackbird"]["E_req"].max(),
         0.85, "Thesis Fig.~A3"),
        ("Mass-growth ratio, brood enlargement \\emph{(fitted)}",
         b["mass_ratio"], 0.914, "Ibis Table 2"),
        ("\\textbf{Wing-growth ratio} \\emph{(predicted)}",
         b["wing_ratio"], 0.998, "Ibis Table 2"),
        ("Peak-mass ratio \\emph{(predicted)}",
         b["peak_enlarged"] / b["peak_reduced"], 0.929, "Ibis Table 2"),
        ("Janoschek $\\delta$, mass", d_mass, emp["mass_reduced"]["delta"],
         "Ibis Fig.~3"),
        ("Janoschek inflection, mass (d)", i_mass,
         emp["mass_reduced"]["inflection"], "Ibis Fig.~3"),
        ("Janoschek $\\delta$, wing", d_wing, emp["wing_reduced"]["delta"],
         "Ibis Fig.~3"),
        ("Janoschek inflection, wing (d)", i_wing,
         emp["wing_reduced"]["inflection"], "Ibis Fig.~3"),
        ("Acute 6.5\\,h mass loss (g)", aa["M_obs"] - bb["M_obs"],
         0.84, "Ibis, gut control"),
        ("\\quad of which digesta (g)", aa["Gc"] - bb["Gc"],
         0.79, "Ibis, gut control"),
        ("$DW/NW$, acute 6.5\\,h fast", dw, TABLE1["by_brood"]["DW_NW"],
         "Ibis Table 1"),
        ("$DM/NM$, acute 6.5\\,h fast \\emph{(see text)}", dm,
         TABLE1["by_brood"]["DM_NM"], "Ibis Table 1"),
    ]
    out = [r"\begin{tabular}{lrrl}", r"\hline",
           r"Quantity & Model & Observed & Source \\", r"\hline"]
    for label, got, want, src in rows:
        out.append(f"{label} & {got:.3f} & {want:.3f} & {src} \\\\")
    out.append(r"\hline")
    out.append(r"\end{tabular}")
    return "\n".join(out)


def main():
    os.makedirs(PAPER, exist_ok=True)
    for name, fn in (("table_parameters", parameters_table),
                     ("table_validation", validation_table)):
        path = os.path.join(PAPER, f"{name}.tex")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(fn() + "\n")
        print(f"  wrote {os.path.relpath(path, ROOT)}")


if __name__ == "__main__":
    main()
