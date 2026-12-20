"""
Four-compartment ODE model of altricial avian chick growth and resource allocation.

Extends the two-compartment (lean / adipose) rate-limiting framework of
Ashton (2000, PhD thesis) and Ashton & Armstrong (2002, Ibis 144: 470-477)
by resolving the lean pool into three functionally distinct compartments:

    W(t)  wing / flight-apparatus structural investment   (g)
    D(t)  digestive + assimilatory tract                  (g)
    S(t)  core somatic lean tissue                        (g)
    F(t)  adipose / lipid reserve                         (g)
    M(t) = W + D + S + F                                  (g)

The organising principle is unchanged from the source framework: tissue
deposition is constrained to a zero-sum metabolic budget frontier

    eps_L * (dW/dt + dD/dt + dS/dt) + eps_F * dF_dep/dt = E_net(t)

where eps_F >> eps_L (~38 vs ~6 kJ/g). Because anhydrous triglyceride costs
roughly six times more energy per gram than hydrated lean tissue, routing
scarce intake into adipose insurance imposes a steep, immediate opportunity
cost on structural growth. Species differ only in the *policy* that resolves
this competition, not in the underlying stoichiometry.

Two allocation controls are distinguished:

    theta(t)   fraction of E_net directed to lean synthesis (vs lipogenesis)
    order      priority ranking among W, D and S when lean energy is scarce

This separation is what lets a single architecture reproduce both the
wing-sparing of Hirundo neoxena (Ashton & Armstrong 2002) and the opposite,
wing-sacrificing response of fat-priority taxa (cf. Congdon 1990, Anous
minutus), since the former is a statement about `order` and the latter about
`theta`.

Author: generated for J. C. Ashton's avian growth modelling project.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.integrate import solve_ivp

# --------------------------------------------------------------------------
# Universal stoichiometric and physiological constants
# --------------------------------------------------------------------------

EPS_L = 6.0     # kJ/g   energetic cost of synthesising wet lean tissue
EPS_F = 38.0    # kJ/g   energetic cost of synthesising anhydrous adipose
ETA_CAT = 34.0  # kJ/g   energy yield from catabolising adipose
ETA_L = 20.0    # kJ/g   energy yield from catabolising lean (terminal only)
F_SWITCH = 0.02  # g      blending scale for the lipid -> lean catabolism handover


# --------------------------------------------------------------------------
# Species parameter container
# --------------------------------------------------------------------------

@dataclass
class Species:
    """Life-history, energetic and allocation parameters for one archetype."""

    key: str
    name: str
    latin: str
    archetype: str

    # --- asymptotic compartment sizes (g) ---
    W_inf: float          # wing / flight apparatus
    D_inf: float          # digestive tract
    S_inf: float          # core soma
    F_inf: float          # adipose ceiling

    # --- intrinsic (maturational) growth rate constants (1/day) ---
    r_W: float            # retained: sets the hatchling wing trajectory
    r_W_sched: float      # rate of the age-based remigial growth schedule
    t_mid_W: float        # day of peak scheduled wing growth
    r_D: float
    r_S: float
    r_F: float

    # --- hatchling initial conditions (g) ---
    W0: float
    D0: float
    S0: float
    F0: float

    # --- provisioning regime ---
    f_meal: float         # meals per day
    m_meal: float         # wet mass per provisioning event (g)
    q_diet: float         # assimilable energy density (kJ/g wet)
    a_assim: float        # assimilation efficiency (dimensionless)

    # --- digestive processing ---
    k_atrophy: float      # fractional rate of gut atrophy while unfed, /day.
                          # NOT free: the Nov 1999 control (n=5) found that
                          # of 0.84 g lost over a 6.5 h fast, 0.79 g was
                          # faeces, leaving at most ~0.05 g for tissue. That
                          # bounds atrophy to ~0.15/day in the swallow.
    tau_gut: float        # mean retention time of digesta, days. Fitted so
                          # the modelled 6.5 h digesta loss equals the
                          # 0.79 g of faeces that control recovered.
    kappa_D: float        # daily energy throughput per g gut (kJ/g/day)
    c_gut: float          # per-meal holding capacity per g gut (g/g)

    # --- maintenance ---
    m0: float             # kJ / g^alpha / day, on total lean
    alpha: float          # allometric maintenance exponent
    mu0: float            # maintenance intensity at hatching, as a fraction
                          # of the mature value (altricial hatchlings are
                          # brooded and metabolically immature)
    p_mu: float           # steepness of metabolic maturation with rel. size
    m_D: float            # extra specific maintenance of gut tissue (kJ/g/day)
    tau_torpor: float     # facultative metabolic downregulation (0-1)

    # --- allocation policy ---
    defend: tuple         # compartments whose growth continues during deficit
    defend_frac: float    # fraction of maturational demand so defended
    policy: str           # 'facultative' | 'fat_priority' | 'lean_priority'
    theta0: float         # fixed lean fraction, used by 'fat_priority'
    theta_max: float      # ceiling on lean fraction
    order: tuple          # priority ranking among ('W','D','S') under scarcity

    # --- pre-fledging recession ---
    delta_max: float      # max fractional adipose mobilisation (1/day)
    t_rec: float          # recession onset age (day)
    s_rec: float          # recession switch steepness (1/day)

    # --- timing and morphology ---
    T_fledge: float       # nestling period (day)
    wing_fledge: float    # wing chord at fledging (mm)
    wing_hatch: float     # wing chord at hatching (mm)
    beta_wing: float      # allometric exponent, wing length on wing mass
    W_ref: float          # wing mass attained at fledging under abundance (g)

    # --- empirical food-supply variability (CV), Ashton (2000) Appendix 3 ---
    V_food: float = 0.10

    @property
    def L_inf(self) -> float:
        return self.W_inf + self.D_inf + self.S_inf

    def wing_length(self, W):
        """Allometric wing chord (mm) from flight-apparatus mass (g).

        Retained so the model remains directly comparable with the field
        measure used by Ashton & Armstrong (2002), where wing chord was the
        proxy for lean growth.
        """
        W = np.maximum(W, self.W0)
        frac = (W - self.W0) / max(self.W_ref - self.W0, 1e-9)
        frac = np.clip(frac, 0.0, 1.5)
        return self.wing_hatch + (self.wing_fledge - self.wing_hatch) * frac ** self.beta_wing


# --------------------------------------------------------------------------
# Feeding regime
# --------------------------------------------------------------------------

@dataclass
class Regime:
    """A provisioning scenario applied multiplicatively to a species."""

    label: str
    f_scale: float = 1.0          # multiplier on meal frequency
    m_scale: float = 1.0          # multiplier on meal size
    q_scale: float = 1.0          # multiplier on diet energy density
    fast_windows: tuple = ()      # ((start_day, end_day), ...) total deprivation
    phi_floor: float = 1.0        # baseline availability multiplier

    def phi(self, t: float) -> float:
        """Food availability in [0, 1] at age t."""
        for (a, b) in self.fast_windows:
            if a <= t < b:
                return 0.0
        return self.phi_floor


ABUNDANCE = Regime("Abundance")
# Sustained restriction: fewer and smaller deliveries, as in a brood enlargement.
STRESS = Regime("Food stress", f_scale=0.88, m_scale=0.91)


# --------------------------------------------------------------------------
# Allocation machinery
# --------------------------------------------------------------------------

def _priority_cascade(E_lean: float, demands: dict, order: tuple) -> dict:
    """Distribute scarce lean energy across compartments by strict priority.

    Each compartment in `order` is served up to its maturational demand
    before the next receives anything. This is what produces wing sparing:
    if 'W' leads the ranking, wing growth is fully defended until the lean
    budget falls below the wing's own demand.

    An empty `order` selects pro-rata allocation instead: every compartment
    is scaled by the same factor. This is the fixed-allocation null model,
    and is the appropriate representation of a balanced somatic strategy --
    growth slows everywhere together rather than being triaged.
    """
    total = sum(demands.values())
    remaining = max(E_lean, 0.0)

    if not order:
        if total <= 0.0:
            return {k: 0.0 for k in demands}
        scale = min(1.0, remaining / total)
        return {k: v * scale for k, v in demands.items()}

    out = {k: 0.0 for k in demands}
    for key in order:
        take = min(demands[key], remaining)
        out[key] = take
        remaining -= take
        if remaining <= 0.0:
            break
    return out


def _theta(policy: str, sp: Species, E_net: float, lean_demand_kJ: float) -> float:
    """Fraction of net energy routed to lean synthesis."""
    if E_net <= 0.0:
        return 0.0
    if policy == "facultative":
        # Hirundo neoxena: take exactly what structural growth can use, bank
        # the remainder as fat. Under scarcity theta -> 1 (wing defended);
        # under abundance theta < 1 and surplus accrues as adipose reserve.
        return min(sp.theta_max, lean_demand_kJ / E_net)
    if policy == "lean_priority":
        # Turdus merula: near-total commitment to structural growth.
        return min(sp.theta_max, max(sp.theta0, lean_demand_kJ / E_net))
    if policy == "fat_priority":
        # Procellariiformes / Apodidae: a fixed, low share reaches structure
        # even when structural demand is unmet, so a lipid buffer always builds.
        return sp.theta0
    raise ValueError(f"unknown policy: {policy}")


def maturity(sp: Species, L: float) -> float:
    """Metabolic maturation factor in (mu0, 1].

    Resting metabolic intensity per gram is low at hatching in altricial
    nestlings and rises as thermoregulatory competence and tissue function
    develop (Ricklefs 1979; Ricklefs et al. 1994). Without this term an
    allometric maintenance coefficient anchored on fledging mass overstates
    hatchling maintenance by an order of magnitude and the chick cannot
    bootstrap out of the hatchling state.
    """
    rel = min(max(L / sp.L_inf, 0.0), 1.0)
    return sp.mu0 + (1.0 - sp.mu0) * rel ** sp.p_mu


def delta_of_t(sp: Species, t: float) -> float:
    """Logistic pre-fledging recession switch (1/day)."""
    z = -sp.s_rec * (t - sp.t_rec)
    if z > 60:
        return 0.0
    return sp.delta_max / (1.0 + math.exp(z))


# --------------------------------------------------------------------------
# Right-hand side
# --------------------------------------------------------------------------

def rhs(t, y, sp: Species, rg: Regime):
    W, D, S, F, Gc = (max(v, 0.0) for v in y)
    L = W + D + S

    # ---- intake, limited both by delivery and by gut capacity -------------
    phi = rg.phi(t)
    m_eff = min(sp.m_meal * rg.m_scale, sp.c_gut * D)       # per-meal ceiling
    I_gross = sp.f_meal * rg.f_scale * m_eff * sp.q_diet * rg.q_scale * phi
    I_cap = sp.kappa_D * D                                   # daily throughput
    I_assim = sp.a_assim * min(I_gross, I_cap)

    # ---- maintenance, with facultative torpor in poor conditions ----------
    torpor = 1.0 - sp.tau_torpor * (1.0 - phi)
    C_maint = (sp.m0 * (L ** sp.alpha) * maturity(sp, L) + sp.m_D * D) * torpor

    E_net = I_assim - C_maint
    delta = delta_of_t(sp, t)

    # ---- maturational demand ----------------------------------------------
    # Wing/flight-apparatus demand follows an ontogenetic timetable rather
    # than attained wing mass. Remigial growth is driven by follicle activity,
    # which is scheduled by age and is only weakly sensitive to the size the
    # wing has so far reached (Ricklefs 1968; Ashton & Armstrong 2002). This
    # distinction is what makes "prioritisation" a meaningful statement: if
    # demand were a logistic in attained W, a chick that fell behind would
    # automatically demand less wing, and no allocation rule could defend it.
    W_sched = sp.W_inf / (1.0 + math.exp(-sp.r_W_sched * (t - sp.t_mid_W)))
    G_W = sp.r_W_sched * W_sched * (1.0 - W_sched / sp.W_inf)
    G_W *= max(0.0, 1.0 - (W / sp.W_inf) ** 6)   # soft structural ceiling

    G = {
        "W": G_W,
        "D": sp.r_D * D * (1.0 - D / sp.D_inf),
        "S": sp.r_S * S * (1.0 - S / sp.S_inf),
    }
    G = {k: max(v, 0.0) for k, v in G.items()}
    demands = {k: EPS_L * v for k, v in G.items()}
    lean_demand = sum(demands.values())

    if E_net >= 0.0:
        th = _theta(sp.policy, sp, E_net, lean_demand)
        alloc = _priority_cascade(th * E_net, demands, sp.order)
        dW = alloc["W"] / EPS_L
        dD = alloc["D"] / EPS_L
        dS = alloc["S"] / EPS_L

        E_fat = E_net - EPS_L * (dW + dD + dS)
        G_F = max(sp.r_F * (F + 0.05) * (1.0 - F / sp.F_inf), 0.0)
        dF = min(E_fat / EPS_F, G_F) - delta * F
    else:
        # ---- negative energy balance -------------------------------------
        # This branch is where the two competing models of Ashton & Armstrong
        # (2002) actually differ, so it is not a single rule.
        #
        # Fat-priority taxa (sp.defend empty): all structural growth arrests
        # and the lipid buffer is spent only on maintenance. Mass is defended,
        # wing growth is sacrificed -- the Black Noddy pattern (Congdon 1990).
        #
        # Lean-priority taxa (sp.defend non-empty): a minimal level of
        # structural growth continues regardless, financed by catabolising
        # adipose. Wing extension is defended at the direct expense of body
        # mass -- the Welcome Swallow pattern.
        #
        # The handover from lipid to somatic catabolism is blended smoothly;
        # a hard switch at F = 0 is a genuine discontinuity in the vector
        # field and sends the stiff solver into a step-size death spiral.
        dW = dD = dS = 0.0
        w = F / (F + F_SWITCH)

        growth_cost = 0.0
        if sp.defend and F > F_SWITCH:
            got = {"W": 0.0, "D": 0.0, "S": 0.0}
            for key in sp.defend:
                got[key] = sp.defend_frac * G[key] * w
            dW, dD, dS = got["W"], got["D"], got["S"]
            growth_cost = EPS_L * (dW + dD + dS)

        # lipid must cover both the maintenance deficit and any defended growth
        dF = w * ((E_net - growth_cost) / ETA_CAT) - delta * F
        dS += (1.0 - w) * (E_net / ETA_L)     # terminal somatic catabolism
    # ---- gut atrophy and digesta ----------------------------------------
    # The digestive tract is the most labile tissue a nestling carries and
    # among the most expensive per gram to maintain. An unfed tract atrophies
    # within hours, and because assimilation capacity is proportional to D,
    # a shrunken tract throttles intake for a day or more after refeeding.
    # This is what makes an acute fast persist: the cost is not the missed
    # meals, it is the reduced capacity to exploit the meals that follow.
    dD -= sp.k_atrophy * D * (1.0 - phi)

    # Digesta. Gut contents are not tissue and are not part of M, but they
    # are part of what a balance reads, so they are tracked separately.
    # The authors' own control measured this directly: of the 0.84 g a
    # swallow chick lost over a 6.5 h fast, 0.79 g was recovered as faeces.
    wet_in = I_gross / max(sp.q_diet * rg.q_scale, 1e-9)
    dGc = wet_in - Gc / sp.tau_gut

    return [dW, dD, dS, dF, dGc]


# --------------------------------------------------------------------------
# Integration
# --------------------------------------------------------------------------

def simulate(sp: Species, rg: Regime = ABUNDANCE, n: int = 1200, t_end=None):
    """Integrate one chick from hatching to fledging.

    Returns a dict of time series plus derived quantities.
    """
    t_end = sp.T_fledge if t_end is None else t_end
    t_eval = np.linspace(0.0, t_end, n)
    # digesta starts at the steady state of a fed chick
    _m0 = min(sp.m_meal * rg.m_scale, sp.c_gut * sp.D0)
    _wet0 = sp.f_meal * rg.f_scale * _m0
    y0 = [sp.W0, sp.D0, sp.S0, sp.F0, _wet0 * sp.tau_gut]

    sol = solve_ivp(
        rhs, (0.0, t_end), y0, args=(sp, rg),
        t_eval=t_eval, method="LSODA",
        rtol=1e-7, atol=1e-9, max_step=0.25,
    )
    if not sol.success:
        raise RuntimeError(f"integration failed for {sp.key}/{rg.label}: {sol.message}")

    W, D, S, F, Gc = sol.y
    M = W + D + S + F

    # recompute diagnostics on the solution grid
    E_net, I_assim, C_maint, theta_t, E_req = [], [], [], [], []
    for i, t in enumerate(sol.t):
        phi = rg.phi(t)
        m_eff = min(sp.m_meal * rg.m_scale, sp.c_gut * D[i])
        Ig = sp.f_meal * rg.f_scale * m_eff * sp.q_diet * rg.q_scale * phi
        Ia = sp.a_assim * min(Ig, sp.kappa_D * D[i])
        L = W[i] + D[i] + S[i]
        Cm = (sp.m0 * L ** sp.alpha * maturity(sp, L)
              + sp.m_D * D[i]) * (1 - sp.tau_torpor * (1 - phi))
        En = Ia - Cm
        Gd = (EPS_L * max(sp.r_W * W[i] * (1 - W[i] / sp.W_inf), 0)
              + EPS_L * max(sp.r_D * D[i] * (1 - D[i] / sp.D_inf), 0)
              + EPS_L * max(sp.r_S * S[i] * (1 - S[i] / sp.S_inf), 0))
        I_assim.append(Ia)
        C_maint.append(Cm)
        E_net.append(En)
        theta_t.append(_theta(sp.policy, sp, En, Gd) if En > 0 else 0.0)

        # Daily energy requirement, as plotted in Fig. A3 of the thesis:
        # maintenance plus the cost of the tissue actually laid down. This
        # is what the chick needs, not what is delivered, and unlike the
        # delivery term it peaks and then falls as growth completes.
        dW_, dD_, dS_, dF_, _ = rhs(t, [W[i], D[i], S[i], F[i], Gc[i]], sp, rg)
        lean_rate = max(dW_, 0.0) + max(dD_, 0.0) + max(dS_, 0.0)
        fat_rate = max(dF_ + delta_of_t(sp, t) * F[i], 0.0)
        E_req.append(Cm + EPS_L * lean_rate + EPS_F * fat_rate)

    return {
        "t": sol.t, "W": W, "D": D, "S": S, "F": F, "M": M,
        "Gc": Gc, "M_obs": M + Gc,
        "L": W + D + S,
        "wing_mm": sp.wing_length(W),
        "E_net": np.array(E_net),
        "I_assim": np.array(I_assim),
        "C_maint": np.array(C_maint),
        "E_req": np.array(E_req),
        "theta": np.array(theta_t),
        "species": sp, "regime": rg,
    }


def interp_at(res, t):
    """Linear interpolation of all state variables at age t."""
    out = {}
    for k in ("W", "D", "S", "F", "M", "wing_mm", "Gc", "M_obs"):
        out[k] = float(np.interp(t, res["t"], res[k]))
    return out


def deprivation_experiment(sp: Species, hours: float = 6.5, day: float = 6.0,
                           window_h: float = 48.0):
    """Replicate the acute deprivation protocol of Ashton & Armstrong (2002).

    Half the brood is deprived for `hours` at age `day`; percentage gains in
    mass and wing length are then compared between deprived and non-deprived
    chicks from the start of deprivation to `window_h` later.

    Returns (DM/NM, DW/NW) -- directly comparable with the published
    0.34 +/- 0.02 and 0.97 +/- 0.03.
    """
    t_end = min(day + window_h / 24.0 + 0.5, sp.T_fledge)
    fed = simulate(sp, ABUNDANCE, n=1600, t_end=t_end)
    dep_regime = Regime("deprived", fast_windows=((day, day + hours / 24.0),))
    dep = simulate(sp, dep_regime, n=1600, t_end=t_end)

    t1 = day
    t2 = day + window_h / 24.0
    a_fed, b_fed = interp_at(fed, t1), interp_at(fed, t2)
    a_dep, b_dep = interp_at(dep, t1), interp_at(dep, t2)

    NM = (b_fed["M"] - a_fed["M"]) / a_fed["M"] * 100.0
    DM = (b_dep["M"] - a_dep["M"]) / a_dep["M"] * 100.0
    NW = (b_fed["wing_mm"] - a_fed["wing_mm"]) / a_fed["wing_mm"] * 100.0
    DW = (b_dep["wing_mm"] - a_dep["wing_mm"]) / a_dep["wing_mm"] * 100.0

    return (DM / NM if NM else float("nan"),
            DW / NW if NW else float("nan"))


def brood_enlargement_experiment(sp: Species, reduction: float = 0.135):
    """Replicate the brood-enlargement experiment of Ashton & Armstrong (2002).

    Chicks in enlarged broods receive proportionally less food for the whole
    nestling period. Growth rates are taken as linear regression slopes over
    exactly the windows the authors used: days 4-12 for mass and days 6-16
    for wing length.

    Observed in Welcome Swallows (their Table 2):
        mass growth 1.69 (enlarged) vs 1.85 (reduced) g/day -> ratio 0.914
        wing growth 4.99 (enlarged) vs 5.00 (reduced) mm/day -> ratio 0.998
        peak mass   17.57 vs 18.92 g                        -> ratio 0.929

    This sustained manipulation is the more informative quantitative test of
    the allocation rule, because unlike the acute 6.5 h deprivation it is not
    confounded by gut contents.
    """
    reduced = simulate(sp, ABUNDANCE)
    enlarged = simulate(sp, Regime("enlarged brood",
                                   f_scale=1.0 - reduction,
                                   m_scale=1.0 - reduction))

    def slope(res, key, t0, t1):
        m = (res["t"] >= t0) & (res["t"] <= t1)
        return float(np.polyfit(res["t"][m], res[key][m], 1)[0])

    # The published windows (days 4-12, 6-16) are defined for a 22-day
    # nestling period; scale them to each species so the same developmental
    # phase is compared.
    k = sp.T_fledge / 22.0
    t_m0, t_m1 = 4.0 * k, min(12.0 * k, sp.T_fledge)
    t_w0, t_w1 = 6.0 * k, min(16.0 * k, sp.T_fledge)

    mass_r = slope(reduced, "M", t_m0, t_m1)
    mass_e = slope(enlarged, "M", t_m0, t_m1)
    wing_r = slope(reduced, "wing_mm", t_w0, t_w1)
    wing_e = slope(enlarged, "wing_mm", t_w0, t_w1)

    return {
        "mass_reduced": mass_r, "mass_enlarged": mass_e,
        "mass_ratio": mass_e / mass_r if mass_r else float("nan"),
        "wing_reduced": wing_r, "wing_enlarged": wing_e,
        "wing_ratio": wing_e / wing_r if wing_r else float("nan"),
        "peak_reduced": float(np.max(reduced["M"])),
        "peak_enlarged": float(np.max(enlarged["M"])),
    }


# --------------------------------------------------------------------------
# Species parameterisation
# --------------------------------------------------------------------------
# Anchors drawn from the source material:
#   * Ashton (2000) Table/Appendix 3: food-supply CV V = 0.05 (Blackbird) and
#     V = 0.33 (Madeiran Storm-Petrel); petrel modelled to day 43 pre-recession.
#   * Ashton (2000) Fig. A3: peak daily energy requirement ~120 kJ/day
#     (Blackbird, ~day 11) and ~155 / ~102 / ~80 kJ/day (petrel max/mean/min);
#     peak mean petrel supply ~85% of Blackbird's.
#   * Ashton (2000) Appendix 7: gut size does NOT limit lean growth in the
#     petrel -- so kappa_D is set non-binding for that species and the
#     constraint is extrinsic (provisioning), as the thesis concludes.
#   * Ashton & Armstrong (2002): swallow nestling period 22 d, peak mass
#     18.9 g (reduced broods), fledging mass ~0.75 of peak, wing growth
#     ~5.0 mm/day over days 6-16; Common Swift 43 g and 42 d.
#   * Draft manuscript Table 2 supplies L_inf, F_inf, r_L, m0 and t_rec,
#     which are partitioned here across W, D and S.

BLACKBIRD = Species(
    key="blackbird", name="Common Blackbird", latin="Turdus merula",
    archetype="Balanced somatic / lean-priority",
    W_inf=14.4, D_inf=10.1, S_inf=47.5, F_inf=4.5,
    r_W=0.34, r_W_sched=0.3441, t_mid_W=11.21, r_D=0.52, r_S=0.38, r_F=0.30,
    W0=0.35, D0=1.05, S0=4.20, F0=0.15,
    f_meal=45.0, m_meal=0.7450, q_diet=5.0, a_assim=0.74,
    k_atrophy=0.147, tau_gut=0.056,
    kappa_D=44.0, c_gut=0.26,
    m0=4.750, alpha=0.72, mu0=0.30, p_mu=0.70, m_D=0.30, tau_torpor=0.0,
    defend=("W",), defend_frac=0.95,
    policy="lean_priority", theta0=0.90, theta_max=0.97,
    order=(),   # balanced: pro-rata, no triage
    delta_max=0.15, t_rec=14.0, s_rec=1.1,
    T_fledge=17.0, wing_fledge=92.0, wing_hatch=4.0, beta_wing=0.80, W_ref=12.009,
    V_food=0.05,
)

SWALLOW = Species(
    key="swallow", name="Welcome Swallow", latin="Hirundo neoxena",
    archetype="Facultative wing-priority",
    W_inf=3.78, D_inf=1.62, S_inf=8.10, F_inf=6.80,
    r_W=0.33, r_W_sched=0.2659, t_mid_W=14.51, r_D=0.50, r_S=0.36, r_F=0.50,
    W0=0.09, D0=0.26, S0=0.75, F0=0.05,
    f_meal=32.0, m_meal=0.6160, q_diet=6.2, a_assim=0.72,
    k_atrophy=0.147, tau_gut=0.0495,
    kappa_D=72.0, c_gut=0.40,
    m0=10.125, alpha=0.72, mu0=0.30, p_mu=0.70, m_D=0.30, tau_torpor=0.05,
    defend=("W",), defend_frac=1.0,
    policy="facultative", theta0=0.0, theta_max=1.0,
    order=("W", "D", "S"),          # wing defended first -- the key contrast
    delta_max=0.60, t_rec=15.5, s_rec=0.95,
    T_fledge=22.0, wing_fledge=104.0, wing_hatch=4.0, beta_wing=0.78, W_ref=3.151,
    V_food=0.18,
)

SWIFT = Species(
    key="swift", name="Common Swift", latin="Apus apus",
    archetype="Obligate fat-priority (+ torpor)",
    W_inf=9.60, D_inf=3.50, S_inf=18.90, F_inf=22.0,
    r_W=0.145, r_W_sched=0.1393, t_mid_W=27.71, r_D=0.30, r_S=0.165, r_F=0.22,
    W0=0.20, D0=0.62, S0=2.00, F0=0.10,
    f_meal=8.0, m_meal=2.2909, q_diet=5.6, a_assim=0.76,
    k_atrophy=0.06, tau_gut=0.12,
    kappa_D=38.0, c_gut=6.00,   # not limiting: delivery-constrained
    m0=5.354, alpha=0.72, mu0=0.32, p_mu=0.70, m_D=0.28, tau_torpor=0.42,   # pronounced torpor
    defend=(), defend_frac=0.0,
    policy="fat_priority", theta0=0.42, theta_max=0.90,
    order=("D", "S", "W"),          # wing sacrificed first
    delta_max=0.26, t_rec=33.0, s_rec=0.55,
    T_fledge=42.0, wing_fledge=168.0, wing_hatch=5.0, beta_wing=0.82, W_ref=7.983,
    V_food=0.30,
)

PETREL = Species(
    key="petrel", name="Madeiran Storm-Petrel", latin="Oceanodroma castro",
    archetype="Obligate fat-priority (pelagic)",
    W_inf=7.92, D_inf=4.68, S_inf=23.40, F_inf=24.0,
    r_W=0.115, r_W_sched=0.0944, t_mid_W=40.90, r_D=0.26, r_S=0.135, r_F=0.20,
    W0=0.25, D0=0.75, S0=2.60, F0=0.20,
    f_meal=1.0, m_meal=13.3129, q_diet=9.3, a_assim=0.84,    # lipid-rich oil
    k_atrophy=0.03, tau_gut=0.3,
    kappa_D=60.0, c_gut=20.00,     # deliberately non-binding: Appendix 7
    m0=6.468, alpha=0.72, mu0=0.32, p_mu=0.70, m_D=0.26, tau_torpor=0.18,
    defend=(), defend_frac=0.0,
    policy="fat_priority", theta0=0.38, theta_max=0.90,
    order=("D", "S", "W"),
    delta_max=0.145, t_rec=44.0, s_rec=0.42,
    T_fledge=62.0, wing_fledge=122.0, wing_hatch=4.0, beta_wing=0.84, W_ref=6.643,
    V_food=0.33,
)

SPECIES = [PETREL, SWIFT, SWALLOW, BLACKBIRD]
BY_KEY = {s.key: s for s in SPECIES}
