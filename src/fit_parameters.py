"""
Parameter estimation for the maintenance coefficient and provisioning rate.

Two quantities are not free in this model, because they are pinned by
independent empirical constraints:

1. Peak assimilated energy, from Ashton (2000) Fig. A3 for the Blackbird
   (~120 kJ/day) and Madeiran Storm-Petrel (mean ~102 kJ/day, i.e. ~85% of
   the Blackbird), and from published nestling DEE for the two aerial
   insectivores.

2. Gross production efficiency -- net tissue accretion as a fraction of
   assimilated energy -- which in altricial nestlings is consistently
   ~0.15-0.25, so maintenance absorbs roughly 75-85% of intake.

The second constraint matters more than it looks. The deprivation result of
Ashton & Armstrong (2002) is a statement about *net* accumulation: a 6.5 h
fast removes ~13.5% of the energy delivered over a 48 h window, but it
removes that energy from the small net surplus rather than from gross
intake. If maintenance takes a fraction phi_m of intake, then

    DM/NM  ~=  1 - 0.135 / (1 - phi_m)

so the observed DM/NM = 0.34 implies phi_m ~= 0.80. The published mass
result therefore *identifies* the maintenance coefficient, and is not a free
knob. This script solves for m0 and meal size that satisfy both constraints,
and prints values to paste into model.py.

Run:  python src/fit_parameters.py
"""

import numpy as np

import model as M
from model import ABUNDANCE, SPECIES, simulate

# Peak assimilated energy targets (kJ/day) and the age at which production
# efficiency is evaluated (mid-nestling, where growth is fastest).
TARGETS = {
    # key:       (peak I_assim, maintenance fraction, eval age as frac of T)
    "blackbird": (120.0, 0.76, 0.55),   # Ashton (2000) Fig. A3
    "petrel":    (104.0, 0.82, 0.55),   # Fig. A3 mean curve (~85% of above)
    "swallow":   (90.0,  0.80, 0.40),   # Bryant & Gardiner (1979) hirundine DEE
    "swift":     (78.0,  0.80, 0.55),   # Apus apus, slow growth + torpor
}


def fit(sp, target_I, maint_frac, eval_frac, rounds=14):
    """Fixed-point solve for (m_meal, m0)."""
    m_meal = sp.m_meal
    m0 = sp.m0
    for _ in range(rounds):
        # (a) meal size to hit the peak assimilated-energy target, given that
        #     intake is delivery-limited rather than gut-limited at the peak
        m_meal = target_I / (sp.a_assim * sp.f_meal * sp.q_diet)
        sp = M.replace(sp, m_meal=m_meal, m0=m0)

        # (b) maintenance coefficient to hit the production-efficiency target
        r = simulate(sp, ABUNDANCE, n=400)
        t_eval = eval_frac * sp.T_fledge
        i = int(np.argmin(np.abs(r["t"] - t_eval)))
        L = r["L"][i]
        D = r["D"][i]
        I = r["I_assim"][i]
        want_maint = maint_frac * I
        m0_new = max((want_maint - sp.m_D * D) / (L ** sp.alpha), 0.05)
        m0 = 0.5 * m0 + 0.5 * m0_new          # damped update
        sp = M.replace(sp, m0=m0)
    return sp, m_meal, m0


def main():
    print(f"{'species':<12}{'m_meal':>10}{'m0':>10}{'peakI':>9}"
          f"{'maintF':>9}{'Mpeak':>9}{'Mfledge':>9}{'fl/pk':>8}")
    out = {}
    for sp in SPECIES:
        tI, mf, ef = TARGETS[sp.key]
        fitted, m_meal, m0 = fit(sp, tI, mf, ef)
        r = simulate(fitted, ABUNDANCE)
        i = int(np.argmin(np.abs(r["t"] - ef * sp.T_fledge)))
        got_mf = r["C_maint"][i] / r["I_assim"][i]
        print(f"{sp.key:<12}{m_meal:10.4f}{m0:10.3f}{r['I_assim'].max():9.1f}"
              f"{got_mf:9.3f}{r['M'].max():9.2f}{r['M'][-1]:9.2f}"
              f"{r['M'][-1] / r['M'].max():8.3f}")
        out[sp.key] = (m_meal, m0)

    print("\nPaste into model.py:")
    for k, (mm, m0) in out.items():
        print(f"  {k:<11} m_meal={mm:.4f}, m0={m0:.3f}")


if __name__ == "__main__":
    main()
