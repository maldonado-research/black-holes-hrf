# Can a finite pulse hide a surface resonance?

**13 December 2026 · Synthetic scalar waves on a rotating surface**

Yes, in this model. Two different surface clocks can return exactly the same total power at every frequency, even when the incoming waves start and stop in finite time. The waves distribute that power differently over latitude. A measurement that retains a little of that angular information can tell the clocks apart.

![Matched total power curves, different outgoing angular densities and separated weighted readings](causal.png)

At detuning 0.626 the constructed waves both reflect **0.21390** of the input power. Giving more weight to the equator changes the two readings to **0.17115** and **0.18412**. These are computed examples in mass units. The proposed measurement requires access to waves at a hypothetical surface. The archived GW250114 detector data do not supply this measurement.

## The question

The [previous calculation](../boundary/) allowed smooth changes in the incoming angular pattern. Its [next experiment](../boundary/NEXT.md) asked whether a single causal history could realize an ambiguity. Here each candidate must use one time history for all frequencies. We allow different histories under the competing hypotheses. Exact support in a finite interval imposes stronger constraints than causality alone.

We use the previous scalar oscillator law, Kerr geometry and two design points $\tau_0=1.3802695723157803$ and $\tau_1=\ln4$. The relation between a coordinate time and a proper oscillator frequency is stipulated. A free clock conversion can absorb a change of $\tau$ before any of the tests here. The incoming directions are expanded in scalar spherical harmonics with azimuthal index $m=2$ and degrees $2,\ldots,L$. Every reflected direction is collected.

## Three results

### 1. How many angular patterns does it take?

For this specific example the first exact match on an open frequency band occurs at **$L=7$**, with six allowed incident modes. The [proof and explicit construction](PROOF.md) give a sharp cutoff.

| Highest degree | What a finite-duration source can do |
|---|---|
| $L\le6$ | Exact agreement of the reflected fraction on an open band is impossible. With $4\le L\le6$ and unrestricted strength, arbitrarily close agreement on a compact positive band is possible. |
| $L\ge7$ | Suitable sources of any positive duration can match total incident power, total reflected power and even the integrated complex overlap of the two fields at every frequency. |

The complex overlap retains some relative phase. The full directional waveforms still differ. The exact construction can require large amplitudes. Exact mathematical uniqueness alone says little about what a noisy instrument can resolve.

### 2. How much source strength can hide two measurements?

A separate experiment allows three incident modes ($L=4$) and reads only two normalized reflected powers at 0.626 and 0.662. Fix the duration to one mass unit. Divide the time integral of the incident field norm by the minimum required spectral amplitude at the two probes. This is an amplitude ratio, not an energy.

| Allowed ratio | Certified outcome |
|---|---|
| At most 1.098 | A weighted sum of the two readings separates the candidates. Its guaranteed absolute tolerance is only $2\times10^{-7}$. |
| 1.102 | Two ordinary pulses under each candidate reproduce both powers, 0.2100 and 0.0824, with unit incident amplitudes. |

The exact transition within that bracket remains open. The [sharp angular bound](BUDGET.md) relates duration and strength to how far the field direction can move. The [matrix certificate](GATE.md) and [finite pulses](TWO_PROBES.md) establish the two sides of the bracket. These are selected design frequencies. Matching the pair is weaker than matching an open band.

### 3. What extra measurement would help?

[Weighting the outgoing power by latitude](ANGULAR.md) at 0.626 separates the two candidates for **any incident angular pattern** under the specified material and calibration. The calculation proves this over the entire angular interval, including independent 0.02% shifts of detuning and line center. A single weighted reading can fail at 0.04% errors. An alternative using two weighted readings cancels a common unknown gain if their relative calibration is sufficiently accurate.

One source control also matters. If the incident intensity distribution is held fixed across the two candidates, their ordinary reflected fractions at 0.626 differ by more than 0.0052 under nominal calibration. The matched example relies on fitting the source separately.

## Reproduce

Use the [existing Python environment](../boundary/README.md#reproduce) at the repository root. The first three checks use Python's standard library. Numerical replay uses NumPy. Matplotlib is needed only to regenerate the plot.

~~~bash
python3 -B research/causal/cutoff.py
python3 -B research/causal/gate.py
python3 -B research/causal/angular.py
.venv/bin/python -B research/causal/coherent.py
.venv/bin/python -B research/causal/two_probe.py
.venv/bin/python -B -m unittest discover -s research/causal -v
.venv/bin/python -B -m unittest discover -s research/boundary -v
python3 tools/verify_release.py
~~~

Expected results include all 16 polynomial coefficient intervals strictly positive, the two source-budget bounds, 24 tests in this directory, 18 earlier surface tests and preserved release integrity. Run [figure.py](figure.py) in a scratch copy to regenerate causal.png. The figure shows the normalized fractions. A common envelope cancels from them.

## What remains open

The primary next test is to drive the boundary from a **specified exterior source**, propagate all emerging modes and ask which angular information reaches a distant observer. Use the same driving histories as a control alongside independent fits. Include propagation losses, feedback stability, temporal filtering, calibration and a noise model. A positive surface result would need to survive this calculation before comparison with a gravitational-wave measurement. Compact support of a detector window does not imply compact support of the incident field.

[Sources and related research](SOURCES.md) records the public projects and literature leads checked for this study. These methods were developed and checked with AI assistance. They have not received external peer review. No priority claim is made. There was no event analysis, HRF detection or confirmation of a quantum horizon. The [Zenodo v5.3 release](https://zenodo.org/records/22400638) remains a separate archival work. Cite this addition by its Git commit.
