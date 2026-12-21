"""
Species parameters and swallow processes used for the submitted manuscript.

model.py is unchanged and supplies the equations. This module replaces its
parameter sets where measurements were found, and adds two processes to the
swallow.

Swallow
1. Fat. The original set reached 36% fat at peak mass. Body composition of
   Welcome Swallow nestlings has not, to our knowledge, been published, so the
   Barn Swallow (Hirundo rustica) is used as a proxy. The eight nestlings
   dissected by Ricklefs (1968, Table 1; 9-19 d old) contained 5.6-11.8% fat,
   mean 7.3%. Sets with 5, 8 and 11% at peak mass are provided; 8% is the
   reference.
2. Pre-fledging mass loss. In the Barn Swallow this is water lost from
   maturing tissue, not fat (Ricklefs 1968). Fat recession is therefore zero,
   and core soma loses wet mass as water on a logistic schedule. Water has no
   energy value, so the energy budget is not affected.
3. Growth curves. Mass and wing chord are fitted to nestlings measured in New
   Zealand by Tarburton (1993), whose chord reaches about 90 mm at 22 days,
   and to the reduced broods of Ashton & Armstrong (2002, Fig. 3).
4. Delivery. Food delivered follows the requirement of a well-fed chick of the
   same age plus a margin, instead of being constant from the first days.
   delivery="constant" restores the original assumption.

Other species: see fit_archetypes.py.

Food shortfall is expressed here as the reduction in total food delivered.
"""

import math
from dataclasses import replace

import numpy as np

import model as base
from model import ABUNDANCE, STRESS, Regime, interp_at

# Tarburton (1993) Figs 2 and 3, digitised means, days 1-22 after hatching.
TARB_DAY = np.arange(1, 23, dtype=float)
TARB_MASS = np.array([1.55, 2.5, 3.65, 5.05, 6.85, 8.85, 10.7, 12.6, 14.15,
                      15.65, 16.65, 17.1, 17.15, 17.15, 17.35, 17.15, 17.0,
                      16.4, 15.65, 15.25, 14.5, 13.9])
TARB_WING = np.array([6.0, 7.0, 8.3, 9.7, 12.3, 15.2, 20.3, 24.7, 30.3, 34.6,
                      39.8, 45.0, 49.0, 53.5, 54.5, 63.0, 65.7, 71.0, 75.2,
                      80.0, 84.0, 90.5])
PEAK_REDUCED = 18.92      # g, reduced broods, Ashton & Armstrong (2002)

# Fitted by fit_archetypes.py
PETREL = replace(base.PETREL, m_meal=13.6790, F_inf=71.2372, delta_max=0.2302,
                 t_rec=49.8349, S_inf=32.5320, m0=5.6198)
SWIFT = replace(base.SWIFT, m_meal=2.7496, F_inf=30.3067, delta_max=0.2187,
                t_rec=31.9314, S_inf=27.5569)
BLACKBIRD = replace(base.BLACKBIRD, F_inf=1.8640, S_inf=47.3213, W_ref=12.0095)

MARGIN = 0.10             # food delivered in excess of requirement
TAU_GUT = 0.0885          # d; gives the 0.79 g of digesta lost in a 6.5 h fast
_SUPPLY = {}              # key -> (age grid, requirement in kJ/d)

# Water loss from core soma: final fraction, midpoint (d), steepness (1/d).
WATER = {}

# Fitted by fit_swallow.py for fat at peak mass of 5, 8 and 11%.
FITS = {
    0.05: (dict(r_W_sched=0.1916, t_mid_W=14.2769, r_D=0.3000, S_inf=15.2815, r_S=0.4414, F_inf=0.9454, m0=7.1312, W_ref=2.8544),
           (0.4018, 19.0282, 0.6427)),
    0.08: (dict(r_W_sched=0.1913, t_mid_W=14.2804, r_D=0.3000, S_inf=14.6319, r_S=0.4373, F_inf=1.5162, m0=7.3011, W_ref=2.8526),
           (0.3879, 18.8431, 0.7044)),
    0.11: (dict(r_W_sched=0.1911, t_mid_W=14.2832, r_D=0.3022, S_inf=13.9609, r_S=0.4354, F_inf=2.0895, m0=7.4869, W_ref=2.8511),
           (0.3772, 18.7084, 0.7762)),
}
FAT_LEVELS = tuple(FITS)


def swallow(fat=0.08, delivery="tracking"):
    """The recalibrated swallow with a given fat share at peak mass."""
    pars, water = FITS[fat]
    key = "swallow" if fat == 0.08 else f"swallow_{fat}"
    if delivery == "constant":
        key += "_constant"
    WATER[key] = water
    sp = replace(base.SWALLOW, key=key, delta_max=0.0, wing_fledge=90.5,
                 wing_hatch=5.0, beta_wing=1.0, **pars)
    if delivery == "tracking":
        if key not in _SUPPLY:
            r = base.simulate(sp)
            _SUPPLY[key] = (r["t"], r["E_req"])
        # parents size meals to the chick, so no per-meal limit applies
        sp = replace(sp, c_gut=1e3, tau_gut=TAU_GUT)
    return sp


def supply_factor(sp, t, margin=None):
    """Food delivered at age t relative to f_meal * m_meal * q_diet."""
    if sp.key not in _SUPPLY:
        assert sp.c_gut < 1e3, f"no supply schedule for {sp.key}"
        return np.ones_like(np.asarray(t, float))
    margin = MARGIN if margin is None else margin
    grid, need = _SUPPLY[sp.key]
    full = sp.a_assim * sp.f_meal * sp.m_meal * sp.q_diet
    return (1.0 + margin) * np.interp(t, grid, need) / full


class Tracking(Regime):
    """A Regime whose delivery follows the chick's age-specific requirement."""

    def __init__(self, rg, sp, margin=None):
        super().__init__(rg.label, 1.0, 1.0, rg.q_scale, rg.fast_windows,
                         rg.phi_floor)
        self.sp, self.margin = sp, margin
        self.level = rg.f_scale * rg.m_scale
        self.phi(0.0)

    def phi(self, t):                # model.rhs calls this before f_scale
        self.f_scale = self.level * float(
            supply_factor(self.sp, t, self.margin))
        return super().phi(t)


for _fat in FAT_LEVELS:            # register every set, also in worker processes
    swallow(_fat)
    swallow(_fat, "constant")
SWALLOW = swallow()
SPECIES = [PETREL, SWIFT, SWALLOW, BLACKBIRD]


def water_fraction(sp, t):
    """Fraction of core-soma wet mass lost as water by age t."""
    if sp.key not in WATER:
        return np.zeros_like(np.asarray(t, float))
    om, tw, s = WATER[sp.key]
    return om / (1.0 + np.exp(-s * (np.asarray(t, float) - tw)))


def simulate(sp, rg=ABUNDANCE, n=1200, t_end=None, margin=None):
    """model.simulate with the swallow's delivery and water loss."""
    if sp.key in _SUPPLY:
        rg = Tracking(rg, sp, margin)
    r = base.simulate(sp, rg, n=n, t_end=t_end)
    lost = water_fraction(sp, r["t"]) * r["S"]
    r["water"] = lost
    r["M"] = r["M"] - lost
    r["M_obs"] = r["M_obs"] - lost
    return r


def shortfall(x, label="shortfall"):
    """Regime delivering a fraction 1 - x of the food given in abundance."""
    k = math.sqrt(1.0 - x)          # shared equally by meal rate and size
    return Regime(label, f_scale=k, m_scale=k)


def brood_experiment(sp, x, margin=None):
    """Growth over the published windows with and without shortfall x."""
    a = simulate(sp, margin=margin)
    b = simulate(sp, shortfall(x), margin=margin)
    k = sp.T_fledge / 22.0

    def slope(r, key, t0, t1):
        m = (r["t"] >= t0 * k) & (r["t"] <= t1 * k)
        return float(np.polyfit(r["t"][m], r[key][m], 1)[0])

    out = {"mass_reduced": slope(a, "M", 4, 12),
           "mass_enlarged": slope(b, "M", 4, 12),
           "wing_reduced": slope(a, "wing_mm", 6, 16),
           "wing_enlarged": slope(b, "wing_mm", 6, 16),
           "peak_ratio": b["M"].max() / a["M"].max(),
           "chord_ratio": b["wing_mm"][-1] / a["wing_mm"][-1]}
    out["mass_ratio"] = out["mass_enlarged"] / out["mass_reduced"]
    out["wing_ratio"] = out["wing_enlarged"] / out["wing_reduced"]
    return out


def deprivation(sp, hours=6.5, day=6.0, window_h=48.0):
    """(DM/NM, DW/NW) for the acute fast; see model.deprivation_experiment."""
    t2 = day + window_h / 24.0
    fast = Regime("deprived", fast_windows=((day, day + hours / 24.0),))
    out = []
    fed, dep = (simulate(sp, r, n=1600, t_end=t2 + 0.5)
                for r in (ABUNDANCE, fast))
    for key in ("M", "wing_mm"):
        gain = [interp_at(r, t2)[key] / interp_at(r, day)[key] - 1.0
                for r in (dep, fed)]
        out.append(gain[0] / gain[1])
    return tuple(out)


def digesta_loss(sp, hours=6.5, day=6.0):
    """(digesta, total) mass lost over the acute fast, g."""
    end = day + hours / 24.0
    r = simulate(sp, Regime("fast", fast_windows=((day, end),)), n=3000,
                 t_end=day + 1.0)
    a, b = interp_at(r, day), interp_at(r, end)
    return a["Gc"] - b["Gc"], a["M_obs"] - b["M_obs"]
