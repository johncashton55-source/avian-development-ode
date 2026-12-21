"""
Produce the standalone figures submitted with the manuscript.

Figure_1.png  Raw growth trajectories, four archetypes x two food regimes.
Figure_2.png  Trajectories normalised to their value at fledging, and fat as a
              percentage of body mass with published measurements.
Figure_3.png  Model trajectories against the Janoschek curves fitted to
              Fig. 3 of Ashton & Armstrong (2002).
Figure_4.png  Reaction norms across a continuous gradient of food shortfall.
Figure_5.png  Single chicks under Poisson provisioning, three allocation rules.
Figure_6.png  Survival and wing development against pulse rate.

Species parameters come from model_revised.py. Figures 5 and 6 use
stochastic.py. Species are identified by colour (Okabe-Ito palette) and line
style.

Run:  python src/make_submission_figures.py          all figures
      python src/make_submission_figures.py 5 6      selected figures
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from empirical import fit_all_fig3, janoschek
from model_revised import (ABUNDANCE, BLACKBIRD, PETREL, STRESS, SWALLOW,
                           SWIFT, shortfall, simulate, swallow)
from stochastic import (DT, LAMBDAS, RULE_NAMES, RULES, SEED, WING_OK,
                        poisson_forcing, run_ensemble, sweep,
                        with_rule)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("FIGURE_FOLDER") or os.path.normpath(
    os.path.join(HERE, "..", "submission_figures"))
DPI = 600

COLOUR = {
    "petrel":    "#0072B2",   # blue
    "swift":     "#D55E00",   # vermillion
    "swallow":   "#009E73",   # bluish green
    "blackbird": "#CC79A7",   # reddish purple
}
DASH = {"petrel": (0, ()), "swift": (0, (6, 2)),
        "swallow": (0, (1, 1.4)), "blackbird": (0, (6, 2, 1, 2))}

RULE_STYLE = {
    "facultative": dict(color="#111111", ls="-"),
    "fat": dict(color="#E69F00", ls=(0, (6, 2))),
    "fixed": dict(color="#3A9BDC", ls=(0, (6, 2, 1, 2))),
}

TEXT = "#191919"
AXIS = "#444444"
REF = "#666666"
GRID = "#e2e2e2"

ORDER = [PETREL, SWIFT, SWALLOW, BLACKBIRD]


def style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8.5,
        "axes.titleweight": "bold",
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.6,
        "axes.labelcolor": TEXT,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.4,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.pad": 2.5,
        "ytick.major.pad": 2.5,
        "axes.labelpad": 2.5,
        "xtick.color": AXIS,
        "ytick.color": AXIS,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.frameon": False,
        "legend.fontsize": 7.5,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def save(fig, number):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"Figure_{number}.png")
    fig.savefig(path, dpi=DPI, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print(f"  wrote {path}")


def headroom(ax, frac):
    """Extend the top of the y axis to leave clear space for a legend."""
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + frac * (hi - lo))


# --------------------------------------------------------------------------
def figure1():
    """Raw trajectories: total mass, compartments, wing chord, energy."""
    fig, axes = plt.subplots(4, 4, figsize=(7.0, 8.6))
    stress_ls = (0, (4, 2))

    for row, sp in enumerate(ORDER):
        a = simulate(sp, ABUNDANCE)
        s = simulate(sp, STRESS)
        c = COLOUR[sp.key]

        ax = axes[row, 0]
        ax.plot(a["t"], a["M"], color=c, lw=1.2, label="abundance")
        ax.plot(s["t"], s["M"], color=c, lw=1.2, ls=stress_ls,
                label="shortfall")
        ax.set_ylabel("Total mass (g)")
        ax.annotate(sp.name, xy=(-0.43, 0.5), xycoords="axes fraction",
                    rotation=90, ha="center", va="center", fontsize=8.5,
                    fontweight="bold", color=TEXT)
        headroom(ax, 0.3)
        ax.legend(loc="upper left")

        ax = axes[row, 1]
        for key, lab, ls in (("W", "wing", "-"), ("D", "gut", stress_ls),
                             ("S", "soma", (0, (1, 1.3))),
                             ("F", "fat", (0, (5, 1.5, 1, 1.5)))):
            ax.plot(a["t"], a[key], color=c, lw=1.1, ls=ls, label=lab)
        ax.set_ylabel("Compartment mass (g)")
        headroom(ax, 0.3)
        ax.legend(loc="upper left", ncol=2, columnspacing=0.8,
                  handlelength=1.6, handletextpad=0.4)

        ax = axes[row, 2]
        ax.plot(a["t"], a["wing_mm"], color=c, lw=1.2)
        ax.plot(s["t"], s["wing_mm"], color=c, lw=1.2, ls=stress_ls)
        ax.axhline(sp.wing_fledge, color=REF, lw=0.6, ls=":")
        ax.set_ylabel("Wing chord (mm)")

        ax = axes[row, 3]
        ax.plot(a["t"], a["I_assim"], color=c, lw=1.2, label="assimilated")
        ax.plot(a["t"], a["C_maint"], color=TEXT, lw=0.9, ls=stress_ls,
                label="maintenance")
        ax.plot(a["t"], a["E_req"], color=REF, lw=0.9, ls=(0, (1, 1.3)),
                label="requirement")
        ax.set_ylabel(r"Energy (kJ d$^{-1}$)")
        if row == 0:
            ax.legend(loc="lower right", handlelength=1.3, labelspacing=0.2,
                      handletextpad=0.4, borderaxespad=0.1)

        for ax in axes[row]:
            ax.set_xlim(0, sp.T_fledge)
        for ax in axes[3]:
            ax.set_xlabel("Age (days)")

    for ax, title in zip(axes[0], ("(a)  Body mass", "(b)  Compartments",
                                   "(c)  Wing chord", "(d)  Energy budget")):
        ax.set_title(title, pad=10)

    fig.tight_layout()
    save(fig, 1)


# Measured fat, % of body mass. Barn Swallow: the eight nestlings of Ricklefs
# (1968, Table 1), lipid summed over components / total mass; age divided by the
# 20 d nestling period. Blackbird fledgelings: Bilby & Widdowson (1971, Table 1).
BARN_AGE = np.array([9.2, 11.1, 11.6, 11.6, 12.7, 15.1, 15.3, 18.9]) / 20.0
BARN_FAT = np.array([5.7, 5.6, 6.5, 8.0, 7.0, 5.9, 7.6, 11.8])
BLACKBIRD_FAT = (0.98, 1.9)


# --------------------------------------------------------------------------
def figure2():
    """Trajectories normalised to their value at fledging."""
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 5.2))
    panels = [("M", "Total mass"), ("W", "Wing compartment"),
              ("wing_mm", "Wing chord"), ("D", "Digestive tract"),
              ("S", "Core soma"), ("F", "Fat content")]
    runs = {sp.key: simulate(sp, ABUNDANCE) for sp in ORDER}

    for ax, letter, (key, title) in zip(axes.ravel(), "abcdef", panels):
        for sp in ORDER:
            a = runs[sp.key]
            y = 100 * a["F"] / a["M"] if key == "F" else a[key] / a[key][-1]
            ax.plot(a["t"] / sp.T_fledge, y,
                    color=COLOUR[sp.key], lw=1.2, ls=DASH[sp.key],
                    label=sp.name)
        ax.set_title(f"({letter})  {title}")
        ax.set_xlabel("Age / age at fledging")
        if key == "F":
            ax.set_ylabel("Fat (% of body mass)")
            ax.set_ylim(0, 60)
            ax.plot(BARN_AGE, BARN_FAT, "o", ms=3.9, mfc="white", mew=0.9,
                    color=COLOUR["swallow"], label="Barn Swallow, measured")
            ax.plot(*BLACKBIRD_FAT, "s", ms=3.9, mfc="white", mew=0.9,
                    color=COLOUR["blackbird"], clip_on=False, zorder=5,
                    label="Blackbird, measured")
            h, lab = ax.get_legend_handles_labels()
            ax.legend(h[-2:], lab[-2:], loc="upper left", handletextpad=0.3)
        else:
            ax.axhline(1.0, color=REF, lw=0.6, ls=":")
            ax.set_ylabel("Value / value at fledging")
        ax.set_xlim(0, 1.0)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, fontsize=8,
               handlelength=3.4, columnspacing=2.4)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, 2)


# --------------------------------------------------------------------------
def figure3(reduction=0.163):
    """Model against the Janoschek curves fitted to the published Fig. 3."""
    emp = fit_all_fig3()
    runs = {"reduced": simulate(SWALLOW, ABUNDANCE),
            "enlarged": simulate(SWALLOW, shortfall(reduction))}
    Mref = float(runs["reduced"]["M"].max())
    Wref = float(runs["reduced"]["wing_mm"].max())

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.9))
    spec = [("mass", "M", Mref, 15.0, "Normalised body mass", "(a)  Body mass"),
            ("wing", "wing_mm", Wref, 21.0, "Normalised wing length",
             "(b)  Wing length")]

    for ax, (var, key, ref, tmax, ylab, title) in zip(axes, spec):
        for treat, col in (("reduced", "#0072B2"), ("enlarged", "#D55E00")):
            e = emp[f"{var}_{treat}"]
            tt = np.linspace(0.5, tmax, 300)
            ax.plot(tt, janoschek(tt, e["A"], e["Y0"], e["k"], e["delta"]),
                    color=col, lw=2.1, alpha=0.32, solid_capstyle="round",
                    label=f"Janoschek fit, {treat} broods")
            ax.plot(e["t"], e["y"], "o", color=col, ms=4.2,
                    markeredgecolor="white", markeredgewidth=0.7, zorder=5,
                    clip_on=False, label=f"observed, {treat} broods")
            r = runs[treat]
            m = r["t"] <= tmax
            ax.plot(r["t"][m], r[key][m] / ref, color=col, lw=1.2,
                    ls=(0, (5, 2)), zorder=4,
                    label=f"model, {treat} broods")
        ax.set_xlabel("Age (days)")
        ax.set_ylabel(ylab)
        ax.set_xlim(0, tmax)
        ax.set_ylim(0, 1.05)
        ax.xaxis.set_major_locator(plt.MultipleLocator(3))
        ax.set_title(title)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8,
               handlelength=3.0, columnspacing=3.0)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    save(fig, 3)


# --------------------------------------------------------------------------
def figure4(n=61):
    """Reaction norms across a continuous food-shortfall gradient."""
    cuts = np.linspace(0.0, 0.45, n)
    store = {}
    constant = swallow(0.08, "constant")
    for sp in [*ORDER, constant]:
        base = simulate(sp, ABUNDANCE)
        M0, W0 = base["M"].max(), base["wing_mm"][-1]
        dM, dW = [], []
        for c in cuts:
            r = simulate(sp, shortfall(c))
            dM.append(100.0 * (r["M"].max() - M0) / M0)
            dW.append(100.0 * (r["wing_mm"][-1] - W0) / W0)
        store[sp.key] = (np.array(dM), np.array(dW))

    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.3))
    for sp in [*ORDER, constant]:
        dM, dW = store[sp.key]
        kw = dict(color=COLOUR.get(sp.key), lw=1.4, ls=DASH.get(sp.key),
                  label=sp.name)
        if sp is constant:
            kw = dict(color=COLOUR["swallow"], lw=0.7, ls="-",
                      label="Welcome Swallow, constant delivery")
        axes[0].plot(dM, dW, **kw)
        axes[1].plot(100 * cuts, dW, **kw)
        # A difference, not a ratio: dW/dM is unstable because its
        # denominator passes through zero at mild shortfall.
        axes[2].plot(100 * cuts, dW - dM, **kw)

    ax = axes[0]
    ax.plot([-90, 0], [-90, 0], color=REF, lw=0.6, ls=":")
    ax.set_xlim(-50, 2)
    ax.set_ylim(-90, 4)
    ax.set_xlabel("Change in peak body mass (%)")
    ax.set_ylabel("Change in wing chord at fledging (%)")
    ax.set_title("(a)  Wing against mass")

    ax = axes[1]
    ax.set_xlim(0, 45)
    ax.set_ylim(-90, 4)
    ax.set_xlabel("Food shortfall (%)")
    ax.set_ylabel("Change in wing chord at fledging (%)")
    ax.set_title("(b)  Wing response")

    ax = axes[2]
    ax.axhline(0.0, color=REF, lw=0.6, ls=":")
    ax.set_xlim(0, 45)
    ax.set_xlabel("Food shortfall (%)")
    ax.set_ylabel(r"Sparing margin, $\Delta W - \Delta M$ (% points)")
    ax.set_title("(c)  Sparing margin")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8,
               handlelength=2.6, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    save(fig, 4)


def figure5(lam=3.0, n=200):
    """One arrival sequence, three rules, for two swallow chicks."""
    sp = SWALLOW
    X = poisson_forcing(lam, sp.T_fledge, n, np.random.default_rng(SEED))
    first = {r: run_ensemble(with_rule(sp, r), X) for r in RULES}
    fac = first["facultative"]["alive"]
    rest = first["fat"]["alive"] & first["fixed"]["alive"]
    chicks = [int(np.flatnonzero(fac & rest)[0]),
              int(np.flatnonzero(~fac & rest)[0])]
    runs = {r: run_ensemble(with_rule(sp, r), X[:, chicks], keep=(0, 1))
            for r in RULES}

    fig, axes = plt.subplots(3, 2, figsize=(7.0, 6.4), sharex=True,
                             sharey="row")
    th = np.arange(X.shape[0]) * DT / 2.0
    for j, i in enumerate(chicks):
        ax = axes[0, j]
        ax.fill_between(th, X[:, i], color="#9a9a9a", lw=0)
        ax.axhline(1.0, color=TEXT, lw=0.6, ls=":")
        for r in RULES:
            tr = runs[r]["trace"][j]
            kw = dict(RULE_STYLE[r], lw=1.2, label=RULE_NAMES[r])
            wing = sp.wing_length(tr[:, 0])
            wing[np.isnan(tr[:, 0])] = np.nan
            t = runs[r]["t"]
            axes[1, j].plot(t, tr[:, 3], **kw)
            axes[2, j].plot(t, wing, **kw)
            if not runs[r]["alive"][j]:
                k = np.flatnonzero(~np.isnan(tr[:, 0]))[-1]
                for ax, v in ((axes[1, j], tr[k, 3]), (axes[2, j], wing[k])):
                    ax.plot(t[k], v, "X", ms=6.5, color=RULE_STYLE[r]["color"],
                            markeredgecolor="white", zorder=6, clip_on=False)
        axes[2, j].axhline(WING_OK * sp.wing_fledge, color=REF, lw=0.6,
                           ls=":")
        axes[2, j].set_xlabel("Age (days)")
        axes[0, j].set_xlim(0, sp.T_fledge)
    for ax, lab in zip(axes[:, 0], ("Relative food supply, $x(t)$",
                                    "Adipose reserve (g)",
                                    "Wing chord (mm)")):
        ax.set_ylabel(lab)
        ax.set_ylim(bottom=0)
    for ax, title in zip(axes.ravel(), (
            "(a)  Chick 1: food supply", "(b)  Chick 2: food supply",
            "(c)  Chick 1: adipose reserve", "(d)  Chick 2: adipose reserve",
            "(e)  Chick 1: wing chord", "(f)  Chick 2: wing chord")):
        ax.set_title(title)
    handles, labels = axes[1, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8,
               handlelength=3.4, columnspacing=2.4)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save(fig, 5)


# --------------------------------------------------------------------------
def figure6():
    """Survival and wing development against the rate of food pulses."""
    res = sweep()
    lam = np.array(LAMBDAS, float)
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 5.2), sharex=True)
    for row, sp in enumerate((SWALLOW, PETREL)):
        for r in RULES:
            pts = [res[sp.key][r][v] for v in LAMBDAS]
            kw = dict(RULE_STYLE[r], lw=1.2, label=RULE_NAMES[r])
            col = RULE_STYLE[r]["color"]
            wing = np.array([p["wing"] for p in pts])
            for ax, mid, band in (
                    (axes[row, 0], [p["survival"] for p in pts],
                     [p["survival_ci"] for p in pts]),
                    (axes[row, 1], wing[:, 1], wing[:, [0, 2]]),
                    (axes[row, 2], [p["success"] for p in pts],
                     [p["success_ci"] for p in pts])):
                band = np.array(band)
                ax.plot(lam, mid, **kw)
                ax.fill_between(lam, band[:, 0], band[:, 1], color=col,
                                alpha=0.18, lw=0)
        axes[row, 0].set_ylabel("Proportion surviving")
        axes[row, 1].set_ylabel("Wing chord / fledging target")
        axes[row, 2].set_ylabel("Proportion fledging successfully")
        axes[row, 1].axhline(WING_OK, color=REF, lw=0.6, ls=":")
        axes[row, 1].set_ylim(0, 1.04)
        for ax in axes[row, [0, 2]]:
            ax.set_ylim(-0.02, 1.02)
        axes[row, 0].annotate(
            f"{sp.name} body plan", xy=(-0.27, 0.5),
            xycoords="axes fraction", rotation=90, ha="center", va="center",
            fontsize=8.5, fontweight="bold", color=TEXT)
    for ax, title in zip(axes.ravel(), (
            "(a)  Survival", "(b)  Wing chord of survivors",
            "(c)  Successful fledging", "(d)  Survival",
            "(e)  Wing chord of survivors", "(f)  Successful fledging")):
        ax.set_title(title)
        ax.set_xscale("log", base=2)
        ax.set_xticks([1, 2, 4, 8, 16, 32], ["1", "2", "4", "8", "16", "32"])
        ax.set_xlim(1, 32)
    for ax in axes[1]:
        ax.set_xlabel(r"Food pulses per day, $\lambda$ (log scale)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8,
               handlelength=3.4, columnspacing=2.4)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    save(fig, 6)


def main():
    style()
    chosen = sys.argv[1:] or list("123456")
    for number in chosen:
        globals()[f"figure{number}"]()


if __name__ == "__main__":
    main()
