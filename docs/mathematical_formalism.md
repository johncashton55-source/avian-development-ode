# Mathematical formalism

A four-compartment model of resource allocation in the altricial nestling.

This document states the model completely: state variables, the feeding
module, the energy budget, the allocation rules, the pre-fledging recession,
and the correspondence between model quantities and the published
measurements used to calibrate them. It is the reference specification for
`src/model.py` and for the browser simulator in `docs/index.html`, both of
which implement exactly the system written here.

---

## 1. State variables

The chick is partitioned into four compartments, each a mass in grams:

| Symbol | Compartment | Content |
|---|---|---|
| `W(t)` | Flight apparatus | Remiges, their follicles, and the pectoral musculature and skeleton that carry them |
| `D(t)` | Digestive tract | Gut tissue, liver, and the machinery of assimilation |
| `S(t)` | Core soma | Everything else structural: skeleton, head, viscera, integument |
| `F(t)` | Adipose reserve | Depot lipid, the only compartment that is routinely catabolised |

Total mass and total lean mass are

$$ M(t) = W + D + S + F, \qquad L(t) = W + D + S. $$

The distinction matters because maintenance scales on lean tissue, whereas
mass — the quantity a field worker weighs — includes a fat store that is
large and labile in some taxa and negligible in others.

### Wing length

Field studies measure wing *chord*, not wing *mass*. The two are related by
an allometric conversion,

$$ \ell(t) = \ell_0 + (\ell_f - \ell_0)\left(\frac{W}{W_{\mathrm{ref}}}\right)^{\beta}, $$

with `ℓ₀` the chord at hatching, `ℓ_f` the chord at fledging, `β ≈ 0.82–0.84`,
and `W_ref` the wing mass actually attained at fledging under food abundance.
Normalising on `W_ref` rather than on the asymptote `W∞` matters: chicks
fledge well short of `W∞`, so normalising on the asymptote systematically
understates the chord.

---

## 2. Feeding and assimilation

Energy arrives in discrete meals, characterised by a delivery rate
`f_meal` (visits per day), a meal size `m_meal` (grams per visit), and a diet
energy density `q_diet` (kJ per gram wet). Two ceilings act on this.

**Per-meal capacity.** A hatchling cannot swallow an adult-sized bolus. The
realised meal is

$$ m_{\mathrm{eff}} = \min\!\left(m_{\mathrm{meal}}, \; c_{\mathrm{gut}} D\right), $$

so the gut's size limits what a single feed can deliver.

**Throughput capacity.** Independently, the tract can only process so much
energy per day:

$$ I_{\mathrm{cap}} = \kappa_D D. $$

Gross and assimilated intake are then

$$ I_{\mathrm{gross}} = f_{\mathrm{meal}} \, m_{\mathrm{eff}} \, q_{\mathrm{diet}} \, \varphi(t), \qquad I = a \,\min\!\left(I_{\mathrm{gross}}, I_{\mathrm{cap}}\right), $$

where `a` is assimilation efficiency and `φ(t) ∈ {0,1}` is the provisioning
indicator, which is zero during an imposed fast.

This construction makes `D` genuinely rate-limiting *when the parameters say
it should be*. For the Madeiran Storm-Petrel the thesis (Appendix 7) is
explicit that the digestive system does **not** limit lean growth and that
provisioning is extrinsically limited, so `c_gut` and `κ_D` are set
deliberately non-binding for that species. Imposing a gut limit there would
have manufactured a constraint the data exclude.

---

## 3. The energy budget

### Maintenance

$$ C = \Big( m_0 \, L^{\alpha} \, \mu(L) + m_D D \Big)\,\big(1 - \tau(1-\varphi)\big). $$

The term `m₀L^α` is standard allometric maintenance with `α ≈ 0.72`. The
term `m_D D` charges the digestive tract separately, because gut tissue is
metabolically expensive out of proportion to its mass.

`μ(L)` is a **metabolic maturation factor**,

$$ \mu(L) = \mu_0 + (1-\mu_0)\left(\frac{L}{L_\infty}\right)^{p}, \qquad \mu_0 \approx 0.30, $$

which rises from roughly a third of the mature value at hatching to unity as
the chick matures. This is not a convenience. Altricial hatchlings are
brooded and metabolically immature, and resting intensity per gram climbs
through the nestling period as thermoregulatory competence develops
(Ricklefs 1979). Without it, an allometric coefficient anchored on fledging
mass demands roughly ten times too much maintenance from a one-gram
hatchling, and the chick cannot bootstrap out of the hatchling state at all —
a failure we observed directly before introducing the term.

`τ` is the depth of facultative hypothermia during a fast; it is substantial
in the Common Swift (`τ = 0.42`), modest in the procellariiform, and zero in
the Blackbird.

### Net energy

$$ E_{\mathrm{net}} = I - C. $$

The sign of `E_net` selects between two qualitatively different regimes.

---

## 4. Maturational demand

Each compartment has a potential growth rate it would realise if energy were
free. For the gut and the soma this is logistic in attained mass:

$$ G_D = r_D D\left(1 - \frac{D}{D_\infty}\right), \qquad G_S = r_S S\left(1 - \frac{S}{S_\infty}\right). $$

The flight apparatus is treated differently, and the difference is central
to the model:

$$ \widetilde{W}(t) = \frac{W_\infty}{1 + e^{-r_W(t - t_W)}}, \qquad G_W = r_W \widetilde{W}\left(1 - \frac{\widetilde{W}}{W_\infty}\right)\left[1 - \left(\frac{W}{W_\infty}\right)^{6}\right]_+ . $$

Wing demand follows an **ontogenetic timetable in age**, not a logistic in
attained wing mass. Remigial growth is driven by follicle activity on a
developmental schedule, and is only weakly sensitive to the size the wing has
so far reached. The bracketed term is a soft structural ceiling that
prevents `W` overshooting its asymptote.

This is not a cosmetic choice. If wing demand were logistic in `W`, then a
chick that fell behind would automatically *demand* less wing, and no
allocation rule could defend wing growth, because there would be nothing left
to defend. Making the schedule age-based is what gives the phrase
"prioritisation of wing growth" any content at all.

The energetic cost of lean tissue is `ε_L ≈ 6 kJ/g`; of depot fat,
`ε_F ≈ 38 kJ/g`. This roughly six-fold asymmetry is the economic fact the
whole model turns on. Lean demand in energy units is `𝒟_k = ε_L G_k`.

---

## 5. Allocation under positive energy balance

When `E_net ≥ 0`, a fraction `θ` of net energy is routed to lean synthesis
and the remainder to fat. Three policies are distinguished:

- **Facultative (wing-priority).** `θ = min(1, 𝒟_total / E_net)`. Lean demand
  is met in full whenever it can be; only genuine surplus becomes fat. This
  is the Welcome Swallow.
- **Lean-priority.** `θ` is held between `θ₀` and `θ_max`, both near unity.
  Fat is a residual. This is the Common Blackbird, for which the thesis
  assumes negligible fat deposition.
- **Fat-priority.** `θ = θ₀ ∈ (0, 0.5)`. A fixed and substantial share of
  energy is committed to the lipid depot regardless of lean demand. This is
  the procellariiform and the Common Swift, for which the reserve is
  insurance against unpredictable provisioning.

The lean budget `θE_net` is then distributed across compartments by a
**priority cascade**: compartments are served to their full demand in a
stated order, each before the next receives anything. An empty order selects
**pro-rata** allocation, in which every compartment is scaled by a common
factor. Pro-rata is the fixed-allocation null model, and is the right
representation of a balanced somatic strategy — growth slows everywhere
together rather than being triaged.

Residual energy becomes fat, subject to a lipogenic ceiling:

$$ \frac{dF}{dt} = \min\!\left(\frac{E_{\mathrm{net}} - \varepsilon_L \sum_k \dot{X}_k}{\varepsilon_F},\; G_F\right) - \delta(t) F. $$

---

## 6. Allocation under negative energy balance

When `E_net < 0` the chick must find energy from its own tissue. Let

$$ w = \frac{F}{F + F_{\mathrm{switch}}}, \qquad F_{\mathrm{switch}} = 0.02\ \mathrm{g}, $$

a smooth indicator of whether a usable lipid reserve remains. Then

$$ \frac{dF}{dt} = w\,\frac{E_{\mathrm{net}} - \varepsilon_L \sum_{k \in \mathcal{P}} \dot{X}_k}{\eta_{\mathrm{cat}}} - \delta(t) F, \qquad \frac{dS}{dt} \mathrel{+}= (1-w)\,\frac{E_{\mathrm{net}}}{\eta_{L}}, $$

with `η_cat ≈ 34 kJ/g` recovered from lipid and `η_L ≈ 20 kJ/g` from lean
tissue once the fat is gone.

The smooth weight `w` is a numerical necessity as well as a biological one.
A hard switch at `F > 0` makes the vector field discontinuous, and LSODA
responds by driving its step size to zero: in testing, the Blackbird
integration hung indefinitely until the switch was smoothed.

**Defended compartments.** Taxa with a defence set `𝒫` continue to build
those compartments during a deficit, financed by catabolising fat:

$$ \dot{X}_k = \phi_{\mathrm{def}}\, G_k \, w, \qquad k \in \mathcal{P}. $$

For the Welcome Swallow `𝒫 = {W}` with `φ_def = 1`: wing extension continues
at the direct expense of body mass. For the fat-priority taxa `𝒫 = ∅`: all
structural growth arrests and the reserve is spent purely on maintenance,
defending mass while sacrificing wing — the Black Noddy pattern (Congdon
1990).

This branch is where the archetypes separate. A universal "all growth
arrests" rule is not neutral: it *is* the fat-priority assumption, and
imposing it on every species collapses all four onto the fixed-allocation
null, which is what we observed before the defence set was introduced.

---

## 7. Pre-fledging recession

Many species peak above fledging mass and then recede. The recession is a
logistic switch in age,

$$ \delta(t) = \frac{\delta_{\max}}{1 + e^{-s(t - t_{\mathrm{rec}})}}, $$

acting only on `F`. Structural tissue is never resorbed. The Welcome Swallow
peaks at up to 134% of fledging mass and fledges at about 0.75 of maximum;
the Blackbird, which deposits almost no fat, shows essentially no recession,
and the model reproduces this without a species-specific exception.

---

## 8. Correspondence with the empirical record

| Model quantity | Observation | Source |
|---|---|---|
| Peak `I` and its timing | Blackbird ~120 kJ/day at day 11; petrel mean plateau ~105 (~85% of Blackbird) | Thesis Fig. A3 |
| Peak mass, fledge/peak | Swallow 18.92 g, 0.75; Blackbird no recession | Ibis Table 2; thesis |
| `ℓ(T_fledge)` | 104 mm (swallow), 92 (blackbird), 168 (swift), 122 (petrel) | Species accounts |
| Mass-growth ratio under brood enlargement | 1.69 / 1.85 = 0.914 | Ibis Table 2 |
| **Wing-growth ratio under brood enlargement** | 4.99 / 5.00 = 0.998 | Ibis Table 2 |
| Curve shape `δ`, inflection age | Janoschek fits to Fig. 3 | Ibis Fig. 3 |
| `DM/NM`, `DW/NW` after a 6.5 h fast | 0.34 ± 0.02, 0.97 ± 0.03 | Ibis Table 1 |

### How the brood manipulation is used

The per-chick reduction in delivery is *not* a published quantity: brood size
was changed from a mean of 1.75 to 4.29, but parents compensate to an
unmeasured degree. Fixing the shortfall at an arbitrary value would make both
the mass and the wing comparison arbitrary. Instead the shortfall is
estimated from the **mass** ratio alone, and the wing ratio is then an
out-of-sample prediction: nothing in the fit sees the wing data. The model
returns a wing ratio of 1.000 against 0.998 observed.

### The acute-deprivation discrepancy, and what the control rules out

The model reproduces `DW/NW` (0.999 against 0.97) and the direction and
significance of the contrast, but returns `DM/NM ≈ 0.79` against 0.34
observed. This is reported rather than tuned away — and the model now says
something sharper about it than that it is unexplained.

A 6.5 h fast withholds about 13.5% of the energy delivered across the 48 h
window, so in a tissue-only budget it cannot remove two thirds of two days'
net accretion unless growth is already near zero. Something must make the
fast *persist*. Two mechanisms could, and both were implemented and tested.

**Digesta.** Gut fill is tracked as a fifth, non-structural quantity,

$$ \frac{dG_c}{dt} = \frac{I_{\mathrm{gross}}}{q_{\mathrm{diet}}} - \frac{G_c}{\tau_{\mathrm{gut}}}, \qquad M_{\mathrm{obs}} = M + G_c . $$

Retention time was fitted so the modelled 6.5 h digesta loss equals the
0.79 g of faeces the control recovered; the model gives 0.79 g, against a
total acute loss of 1.00 g (observed 0.84). But digesta cannot move the
48 h ratio. Chicks were weighed at the start of deprivation and again on the
second morning, at a comparable point in the daily cycle, so gut fill is
similar at both endpoints and very largely cancels.

**Gut atrophy.** This *would* persist: the tract is the most labile tissue a
nestling carries, it atrophies within hours when unfed, and since
assimilation capacity is proportional to `D`, a shrunken tract throttles
intake for a day or more after refeeding. It is implemented as

$$ \dot{D} \mathrel{-}= k_{\mathrm{atr}} D (1 - \varphi) . $$

But the same control bounds it. Of the 0.84 g lost, 0.79 g was faeces,
leaving at most about 0.05 g for tissue of any kind, which caps
`k_atr ≈ 0.15 /day` in the swallow. Atrophy large enough to shift `DM/NM`
would have produced a non-faecal loss several times larger than was
measured. At the value the control permits, `DM/NM` returns to 0.79.

**The conclusion.** The residual cannot be located in the individual energy
budget at all. The control was collected to show that acute mass loss was
gut clearance rather than tissue catabolism, and hence that the deprivation
effect was not a weighing artefact. Read as a constraint on a mechanistic
model, it does more: it excludes the two obvious physiological routes by
which a short fast might depress growth for two days. What remains is
brood-level — reduced begging vigour and competitive asymmetry against
unmanipulated siblings once the chick is returned — which is a property of a
brood, not of a chick.

The sustained manipulation is free of this confound and is accordingly the
primary quantitative test.

---

## 9. Numerical implementation

The Python reference integrates with `scipy.integrate.solve_ivp` using
LSODA, `rtol = 1e-7`, `atol = 1e-9`, and a maximum step of 0.25 days. The
browser simulator uses classical fixed-step RK4 at `h = 0.005` days. The two
implementations are independent and agree on peak mass, fledging mass and
fledging wing chord to three significant figures for all four species, which
is the most useful check available that neither contains a transcription
error.

The parameters in `docs/index.html` are generated directly from `model.py` by
`src/build_simulator.py`; there is no second copy to drift.

---

## References

Congdon, B.C. (1990) Brood enlargement and postnatal development in the
Black Noddy *Anous minutus*. *Emu* 90: 241–247.

Ricklefs, R.E. (1979) Adaptation, constraint, and compromise in avian
postnatal development. *Biological Reviews* 54: 269–290.

Ashton, J.C. (2000) *The Evolution of Avian Growth Rates in Variable
Environments*. Unpublished PhD thesis, Massey University, New Zealand.

Ashton, J.C. & Armstrong, D.P. (2002) Facultative prioritization of wing
growth in the Welcome Swallow *Hirundo neoxena*. *Ibis* 144: 470–477.
