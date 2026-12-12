# Research handoff · 12 December 2026

The starting point is the [synthetic example](README.md). Keep its cases as regression tests. Record each further result separately with its assumptions, code revision, command, failure cases and a decision about which claims survive. Preserve the archived v5.3 distribution.

| Completed question | Decision | Reproduction |
|---|---|---|
| Can a causal surface oscillator balance signed energy and torque? | Yes, under the prescribed scalar law. Exterior and reservoir dynamics remain open. | [Balance tests](test_balance.py) |
| Does integrated power fix the clock? | A scale ambiguity or a flat line can defeat it. | [Ray and scale tests](test_response.py) |
| Does spectral smoothness suffice? | No for the three-mode model with independently fitted, frequency-dependent illumination. | [Axis certificate](certify.py) and [construction](match.py) |
| Do two frequencies suffice for fixed illumination? | Yes through angular degree four in this example. They fail at degree five. | [Form tests](test_modes.py) and [crossing proof](pair.py) |

## Next experiment

**How much frequency dependence can a causal source actually produce?** Restrict the incident pattern before trying another frequency search. Smoothly matched spectra can require arbitrary sources. A finite causal source model would connect the frequencies instead of fitting each freely.

1. Start with a scalar control. In flux-orthonormal angular coordinates take an incident vector $a(q)=\int_0^T f(t)e^{iqt}\,dt$ at positive detuning, with common time origin, finite duration, $\int\|f\|dt\le B$ and a verified amplitude floor $\|a\|\ge m_0>0$ at both probes. Use the same declared support and budget in both hypotheses. Include $L=4$ and $L=5$. These controls are assumptions until a source calculation supports them.
2. A conservative first check follows from removing a common phase at the midpoint of the time window. The difference between the two phase-adjusted vectors is bounded by $B T |q_b-q_a|/2$. Normalization costs at most a factor $2/m_0$ by the triangle inequality. Total variation of the normalized angular intensities is at most the norm difference of the normalized fields by Cauchy–Schwarz. Thus $\delta\le\min(1,B T |q_b-q_a|/m_0)$. Compare to the [three-mode budget](PROOF.md#how-much-change-is-allowed). A loose upper bound alone cannot demonstrate an alias.
3. Search for explicit causal source pairs under independently justified duration, amplitude and bandwidth constraints. Verify any intersection in the original power variables and test against phase or additional angular channels. If a positive margin is claimed, bound the full admitted parameter sets and discretization error. Include the four-mode counterexample as a failure control for the two probes. A constant angular vector times a common nonvanishing scalar spectrum already permits that example when its envelope meets the budget.
4. Before relating the exercise to gravitational radiation, specify an exterior propagation model, mode content, observable at infinity, stability, reservoir evolution, calibration and a physically independent relation for $K$. Replace scalar harmonics by the appropriate gravitational variables with their energy normalization and constraints. Exclude or bound zeros, reference-plane freedom, time shifts and truncation losses. The assumed scalar clock law cannot substitute for this work.
5. Compare against existing rotating-body dissipation, black-hole perturbation, echo transfer and inverse-scattering literature before making any novelty claim. Follow the [event protocol](../../release/v5.3/NEXT_ANALYSIS_PROTOCOL_DRAFT.md) before analyzing strain. No event data enter this step.

A failure to separate the clocks is a reportable result about the stated model. Do not use an exploratory synthetic score as an event significance, infer an exact constant from a two-point comparison, or attach these files to the v5.3 DOI as if they were part of that deposit.
