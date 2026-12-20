"""
Produce the manuscript figures.

Figure 1  Raw growth trajectories, four archetypes x two food regimes.
Figure 2  Trajectories normalised to their value at fledging.
Figure 3  Reaction norms: change in wing growth against change in body mass
          across a continuous gradient of food shortfall.
Figure 4  Model trajectories against the Janoschek curves fitted to Fig. 3 of
          Ashton & Armstrong (2002).

Every figure is written at 300 dpi PNG and as vector PDF.

Colour: the Okabe-Ito colourblind-safe palette. Pairwise separation was
checked in OKLab under simulated deuteranopia, protanopia and tritanopia;
the weakest pair separates by dE = 8.2 (x100), above the dE >= 8 floor, and
all pairs clear dE >= 15 for normal vision. Species identity additionally
carries line style and a line-art inset, so it never rests on colour alone
and survives greyscale printing.

Run:  python src/run_simulations.py
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from empirical import fit_all_fig3, janoschek
from make_assets import ASSET_FOR, draw_bird
from model import (ABUNDANCE, BLACKBIRD, PETREL, SPECIES, STRESS, SWALLOW,
                   SWIFT, Regime, simulate)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
FIGS = os.path.join(ROOT, "figures")

# Okabe-Ito, assigned in fixed order and never cycled.
COLOUR = {
    "petrel":    "#0072B2",   # blue
    "swift":     "#D55E00",   # vermillion
    "swallow":   "#009E73",   # bluish green
    "blackbird": "#CC79A7",   # reddish purple
}
DASH = {"petrel": (0, ()), "swift": (0, (6, 2)),
        "swallow": (0, (1, 1.4)), "blackbird": (0, (6, 2, 1, 2))}

TEXT = "#191919"
MUTED = "#666666"
GRID = "#dcdcdc"

ORDER = [PETREL, SWIFT, SWALLOW, BLACKBIRD]


def style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.edgecolor": MUTED,
        "axes.linewidth": 0.7,
        "axes.labelcolor": TEXT,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "grid.alpha": 0.9,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.frameon": False,
        "legend.fontsize": 7.5,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def tidy(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="both")


def save(fig, name):
    os.makedirs(FIGS, exist_ok=True)
    png = os.path.join(FIGS, f"{name}.png")
    pdf = os.path.join(FIGS, f"{name}.pdf")
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {os.path.relpath(png, ROOT)} and "
          f"{os.path.relpath(pdf, ROOT)}")


def inset_bird(ax, sp, loc="lower right", frac=0.34):
    """Put the species outline inside an axes.

    Drawn into a child axes with equal aspect rather than in data
    coordinates: the parent axes have different data-to-pixel scales on the
    two axes, so a shape whose proportions are correct in data units renders
    distorted on the page.
    """
    boxes = {
        "lower right": [1.0 - frac, 0.02, frac, frac],
        "lower left": [0.02, 0.02, frac, frac],
        "upper left": [0.02, 1.0 - frac, frac, frac],
    }
    sub = ax.inset_axes(boxes.get(loc, boxes["lower right"]))
    sub.set_xlim(-20, 360)
    sub.set_ylim(0, 260)
    sub.set_aspect("equal")
    sub.set_axis_off()
    sub.patch.set_alpha(0.0)
    draw_bird(sub, ASSET_FOR[sp.key], bbox=(-20, 0, 380, 260),
              lw=0.8, color=TEXT, zorder=3)
    return sub


# --------------------------------------------------------------------------
def figure1():
    """Raw trajectories: total mass, compartments, wing chord, energy."""
    fig, axes = plt.subplots(4, 4, figsize=(11.2, 11.0))

    for row, sp in enumerate(ORDER):
        a = simulate(sp, ABUNDANCE)
        s = simulate(sp, STRESS)
        c = COLOUR[sp.key]

        # --- total mass -------------------------------------------------
        ax = axes[row, 0]
        ax.plot(a["t"], a["M"], color=c, lw=2.0, label="abundance")
        ax.plot(s["t"], s["M"], color=c, lw=2.0, ls=(0, (4, 2)), alpha=0.85,
                label="food stress")
        ax.axvline(sp.T_fledge, color=MUTED, lw=0.7, ls=":")
        ax.set_ylabel(f"{sp.name}\n\ntotal mass  (g)", fontsize=8.5)
        if row == 0:
            ax.set_title("Body mass")
        tidy(ax)
        inset_bird(ax, sp, "lower right")
        if row == 0:
            ax.legend(loc="upper left", fontsize=7)

        # --- compartments under abundance -------------------------------
        ax = axes[row, 1]
        for key, lab, ls in (("W", "wing W", "-"), ("D", "gut D", (0, (4, 2))),
                             ("S", "soma S", (0, (1, 1.3))),
                             ("F", "fat F", (0, (5, 1.5, 1, 1.5)))):
            ax.plot(a["t"], a[key], color=c, lw=1.6, ls=ls, label=lab)
        ax.axvline(sp.T_fledge, color=MUTED, lw=0.7, ls=":")
        ax.set_ylabel("compartment mass  (g)")
        if row == 0:
            ax.set_title("Compartments (abundance)")
        ax.legend(loc="upper left", ncol=2, fontsize=6.5)
        tidy(ax)

        # --- wing chord --------------------------------------------------
        ax = axes[row, 2]
        ax.plot(a["t"], a["wing_mm"], color=c, lw=2.0)
        ax.plot(s["t"], s["wing_mm"], color=c, lw=2.0, ls=(0, (4, 2)),
                alpha=0.85)
        ax.axhline(sp.wing_fledge, color=MUTED, lw=0.7, ls=":")
        ax.set_ylabel("wing chord  (mm)")
        if row == 0:
            ax.set_title("Flight apparatus")
        tidy(ax)

        # --- energy --------------------------------------------------------
        ax = axes[row, 3]
        ax.plot(a["t"], a["I_assim"], color=c, lw=1.8, label="assimilated")
        ax.plot(a["t"], a["C_maint"], color=TEXT, lw=1.2, ls=(0, (4, 2)),
                label="maintenance")
        ax.plot(a["t"], a["E_req"], color=MUTED, lw=1.2, ls=(0, (1, 1.3)),
                label="requirement")
        ax.set_ylabel("energy  (kJ/day)")
        if row == 0:
            ax.set_title("Energy budget (abundance)")
            ax.legend(loc="lower right", fontsize=6.5)
        tidy(ax)

        for ax in axes[row]:
            ax.set_xlim(0, sp.T_fledge)
            if row == 3:
                ax.set_xlabel("age  (days)")

    fig.suptitle("Figure 1.  Growth trajectories of four altricial archetypes "
                 "under food abundance and food stress",
                 fontsize=11, fontweight="bold", y=0.998)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    save(fig, "figure1_raw_trajectories")


# --------------------------------------------------------------------------
def figure2():
    """Trajectories normalised to their value at fledging."""
    fig, axes = plt.subplots(2, 3, figsize=(11.2, 6.6))
    panels = [("M", "total mass"), ("W", "wing compartment"),
              ("wing_mm", "wing chord"), ("D", "digestive tract"),
              ("S", "core soma"), ("F", "adipose reserve")]

    for ax, (key, title) in zip(axes.ravel(), panels):
        for sp in ORDER:
            a = simulate(sp, ABUNDANCE)
            ref = a[key][-1]
            if abs(ref) < 1e-9:
                ref = max(np.max(a[key]), 1e-9)
            ax.plot(a["t"] / sp.T_fledge, a[key] / ref,
                    color=COLOUR[sp.key], lw=1.9, ls=DASH[sp.key],
                    label=sp.name)
        ax.axhline(1.0, color=MUTED, lw=0.7, ls=":")
        ax.axvline(1.0, color=MUTED, lw=0.7, ls=":")
        ax.set_title(title)
        ax.set_xlabel("age / age at fledging")
        ax.set_ylabel(r"$X(t)\,/\,X(T_{\mathrm{fledge}})$")
        ax.set_xlim(0, 1.05)
        tidy(ax)

    # species key: outline + name, so identity carries shape as well as
    # colour and line style
    for i, sp in enumerate(ORDER):
        kx = 0.085 + i * 0.228
        kax = fig.add_axes([kx, 0.935, 0.085, 0.060])
        kax.set_xlim(-20, 360)
        kax.set_ylim(0, 260)
        kax.set_aspect("equal")
        kax.set_axis_off()
        draw_bird(kax, ASSET_FOR[sp.key], bbox=(-20, 0, 380, 260),
                  lw=0.8, color=COLOUR[sp.key])
        fig.text(kx + 0.095, 0.957, sp.name, fontsize=7.5, color=TEXT,
                 va="center", ha="left")

    fig.suptitle("Figure 2.  Normalised growth trajectories: the shape of "
                 "development, with scale divided out",
                 fontsize=11, fontweight="bold", y=1.035)
    fig.tight_layout(rect=(0, 0, 1, 0.905))
    save(fig, "figure2_normalised")


# --------------------------------------------------------------------------
def figure3(n=22):
    """Reaction norms across a continuous food-shortfall gradient."""
    cuts = np.linspace(0.0, 0.28, n)
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 4.2))

    store = {}
    for sp in ORDER:
        base = simulate(sp, ABUNDANCE)
        M0, W0 = base["M"].max(), base["wing_mm"][-1]
        dM, dW = [], []
        for c in cuts:
            r = simulate(sp, Regime("g", f_scale=1 - c, m_scale=1 - c))
            dM.append(100.0 * (r["M"].max() - M0) / M0)
            dW.append(100.0 * (r["wing_mm"][-1] - W0) / W0)
        store[sp.key] = (np.array(dM), np.array(dW))

    # (a) phase plot
    ax = axes[0]
    for sp in ORDER:
        dM, dW = store[sp.key]
        ax.plot(dM, dW, color=COLOUR[sp.key], lw=2.0, ls=DASH[sp.key],
                label=sp.name)
        ax.plot(dM[-1], dW[-1], "o", color=COLOUR[sp.key], ms=5,
                markeredgecolor="white", markeredgewidth=1.0)
    lim = [-45, 3]
    ax.plot(lim, lim, color=MUTED, lw=0.8, ls=":")
    ax.text(-34, -30, "isometric sacrifice", color=MUTED, fontsize=6.8,
            rotation=34, ha="center", va="center")
    ax.annotate("wing spared", xy=(-26, -6), fontsize=7, color=MUTED,
                style="italic")
    ax.annotate("wing sacrificed", xy=(-20, -40), fontsize=7, color=MUTED,
                style="italic")
    ax.set_xlim(*lim)
    ax.set_ylim(-62, 4)
    ax.set_xlabel(r"change in peak body mass  (%)")
    ax.set_ylabel(r"change in wing chord at fledging  (%)")
    ax.set_title("(a)  Reaction norm, wing against mass")
    ax.legend(loc="lower right", fontsize=7)
    tidy(ax)

    # (b) wing response vs shortfall
    ax = axes[1]
    for sp in ORDER:
        _, dW = store[sp.key]
        ax.plot(100 * cuts, dW, color=COLOUR[sp.key], lw=2.0,
                ls=DASH[sp.key], label=sp.name)
    ax.annotate("swallow holds wing growth\nto ~15% shortfall,\nthen defence breaks down",
                xy=(15.5, -2), xytext=(17.5, -26), fontsize=6.6, color=MUTED,
                ha="left",
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.7))
    ax.set_xlabel("food shortfall  (%)")
    ax.set_ylabel("change in wing chord  (%)")
    ax.set_title("(b)  Flight apparatus")
    tidy(ax)

    # (c) sparing margin. A difference, not a ratio: dW/dM is unstable
    # because its denominator passes through zero at mild shortfall.
    ax = axes[2]
    for sp in ORDER:
        dM, dW = store[sp.key]
        ax.plot(100 * cuts, dW - dM, color=COLOUR[sp.key], lw=2.0,
                ls=DASH[sp.key], label=sp.name)
    ax.axhline(0.0, color=MUTED, lw=0.8, ls=":")
    ax.text(0.6, 1.4, "wing spared relative to mass", color=MUTED,
            fontsize=6.8, style="italic")
    ax.text(0.6, -5.0, "wing sacrificed first", color=MUTED,
            fontsize=6.8, style="italic")
    ax.set_xlabel("food shortfall  (%)")
    ax.set_ylabel(r"sparing margin  $\Delta W - \Delta M$  (% points)")
    ax.set_title("(c)  Above zero, the wing is protected")
    tidy(ax)

    fig.suptitle("Figure 3.  Reaction norms across a gradient of food "
                 "shortfall: who sacrifices what",
                 fontsize=11, fontweight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure3_reaction_norms")


# --------------------------------------------------------------------------
def figure4(reduction=0.154):
    """Model against the Janoschek curves fitted to the published Fig. 3."""
    emp = fit_all_fig3()
    runs = {"reduced": simulate(SWALLOW, ABUNDANCE),
            "enlarged": simulate(SWALLOW, Regime("enlarged",
                                                 f_scale=1 - reduction,
                                                 m_scale=1 - reduction))}
    Mref = float(runs["reduced"]["M"].max())
    Wref = float(runs["reduced"]["wing_mm"].max())

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.4))
    spec = [("mass", "M", Mref, 15.0, "normalised body mass"),
            ("wing", "wing_mm", Wref, 21.0, "normalised wing length")]

    for ax, (var, key, ref, tmax, ylab) in zip(axes, spec):
        for treat, col in (("reduced", "#0072B2"), ("enlarged", "#D55E00")):
            e = emp[f"{var}_{treat}"]
            tt = np.linspace(0.5, tmax, 300)
            ax.plot(tt, janoschek(tt, e["A"], e["Y0"], e["k"], e["delta"]),
                    color=col, lw=2.6, alpha=0.30, solid_capstyle="round",
                    label=f"Janoschek fit, {treat} brood")
            ax.plot(e["t"], e["y"], "o", color=col, ms=5.5,
                    markeredgecolor="white", markeredgewidth=1.0, zorder=5,
                    label=f"digitised Fig. 3, {treat}")
            r = runs[treat]
            m = r["t"] <= tmax
            ax.plot(r["t"][m], r[key][m] / ref, color=col, lw=1.7,
                    ls=(0, (5, 2)), zorder=4,
                    label=f"mechanistic model, {treat}")
        if var == "wing":
            ax.annotate("both treatments coincide:\nwing growth is fully defended",
                        xy=(0.42, 0.90), xycoords="axes fraction",
                        fontsize=7.0, color=MUTED, style="italic")
        ax.set_xlabel("age  (days)")
        ax.set_ylabel(ylab)
        ax.set_xlim(0, tmax)
        d_emp = emp[f"{var}_reduced"]["delta"]
        ax.set_title(f"({'a' if var == 'mass' else 'b'})  "
                     f"{var.capitalize()}:  "
                     r"$\delta_{\mathrm{emp}}=$" + f"{d_emp:.2f}")
        tidy(ax)

    axes[0].legend(loc="upper left", fontsize=6.4, ncol=1)
    fig.suptitle("Figure 4.  Mechanistic trajectories against the Janoschek "
                 "curves fitted to Ashton & Armstrong (2002), Fig. 3",
                 fontsize=10.5, fontweight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save(fig, "figure4_janoschek_comparison")


def main():
    style()
    os.makedirs(FIGS, exist_ok=True)
    print("rendering figures")
    figure1()
    figure2()
    figure3()
    figure4()
    print("done")


if __name__ == "__main__":
    main()
