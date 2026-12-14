# Can a distant observer distinguish two surface clocks?

**14 December 2026 · Methods note · Synthetic massless scalar waves**

The [previous study](../causal/ANGULAR.md) found a way to distinguish two proposed resonance frequencies by measuring reflected power at different latitudes **on the surface**. Here we propagate the wave through a rotating Kerr exterior. Moving the same measurement out to infinity destroys its guarantee. Keeping the phase of the wave and measuring several frequencies gives a different way to tell the models apart, provided we can constrain the source.

![At the surface the two weighted power ranges are disjoint. Far away they overlap. For one viewing direction, four complex samples separate two modes but fail for three. Six samples separate three modes.](observer.png)

*Panel A uses detuning 0.626. The top bars show sampled extrema of the local weighted power, which bound its averages up to sampling error. The lower bars use all mixtures of two incident spheroidal modes at infinity. Each location uses its own incident power. Panel B uses a fixed spherical source pattern at infinity and zooms in on small relative time shifts. Those percentages measure a distance between complex signals.*

## What changes with distance?

We impose a reflecting and absorbing material at radius $2.4M$ with spin parameter $0.7M$. A “clock” means its proper resonance frequency in this model. We compare $\tau_0=1.3802695723157803$ with $\tau_1=\ln 4$ at the stipulated scale $K=s=1$. We send a wave in from infinity and keep the whole returning field, including the part scattered by the exterior. We do not assume access to a separately identified echo.

At detuning 0.626, sending the same pure degree-2 spheroidal wave in both runs returns **3.82%** and **5.17%** of incident power to infinity. But either clock can give a weighted return of 10% with an appropriate mixture of the first two incident modes. No single threshold on this weighted power works for those sources. [Propagation equations and second probe](METHOD.md)

There is also a limit on how much the material can change the signal. When the incident wave is **identical** under both clocks, the absolute change in total returned power is **less than 4.4542 percentage points** of incident power. This holds at every positive co-rotating frequency with positive frequency at infinity, for the stated material in any common finite spheroidal truncation. The proof uses flux conservation and dissipation. It gives an upper bound, with no guarantee of a detectable difference. [Proof and exact constant checks](BOUND.md)

## A different experiment from one direction

Suppose we know the viewing direction and the relative spectrum of the incident wave. The source can have an unknown overall strength, phase, arrival time and angular mixture. Each candidate clock can choose these independently. The angular mixture must stay fixed across frequencies. We sample both amplitude and phase of the outgoing scalar field in one direction, $\cos\theta=0.4$.

| Allowed incoming spherical degrees, $m=2$ | Frequencies | Smallest relative difference after fitting |
|---|---:|---:|
| 2, 3 | 4 | 0.3498% to 0.3499% |
| 2, 3, 4 | Same 4 | **Zero** |
| 2, 3, 4 | 6 | 0.0704% to 0.0705% |

The four detunings are 0.602, 0.626, 0.650 and 0.674 in inverse mass units. The six also include 0.578 and 0.698. The relative difference is the norm of the best competing residual divided by the norm of the true signal, minimized over the allowed true sources. The table assumes a flat relative complex spectrum up to time translation. **Drop any one frequency** from either successful design and exact matches become possible. The count alone does not guarantee success for a different choice of frequencies.

[Exact arithmetic](delay.py) proves these intervals for the [36 complex response entries](transfer.csv), including every possible time shift. A separate [derivation](DELAY.md) gives error budgets for short nonnegative pulse envelopes and shows how freely fitted envelopes defeat the test even with finite support. The numerical construction of those entries has independent checks and resolution tests. We have no rigorous error bound connecting this table to a continuum solution.

## What this means for HRF

The result identifies a requirement for a future experiment. Constraining the angular content and relative phases of the incoming waves matters as much as the number of frequencies. The small residuals show how easily source or calibration errors could mask a difference. An independently adjustable clock scale can [erase the distinction altogether](../boundary/README.md).

This is a controlled scattering experiment with a hypothetical material outside the Kerr horizon. It uses no event data, gravitational perturbations, detector noise model or merger excitation calculation. It establishes no HRF detection, horizon quantization, identification of $\ln4$, or new law of gravity. The frequencies were explored in simulation. These percentages have no statistical confidence interpretation. The [Zenodo v5.3 archive](https://doi.org/10.5281/zenodo.22400638) is unchanged. Cite this GitHub methods note separately by commit.

**Next test.** Replace the prescribed incident wave by a localized exterior source with a specified motion. Include its direct emission together with the surface response. Vary the source location, orientation and time profile under both hypotheses. Check whether the angular and spectral restrictions survive before proposing a gravitational-wave statistic.

## Reproduce from the repository root

Python 3.12 was used. The first two checks need only the standard library. The rest use the pinned scientific packages, including mpmath for the slower radial reference.

~~~bash
python3 -B research/exterior/bound.py
python3 -B research/exterior/delay.py
python3 -m venv .venv
.venv/bin/python -m pip install -r research/exterior/reference-requirements.txt
export OPENBLAS_NUM_THREADS=1
.venv/bin/python -B -m unittest discover -s research/exterior -v
.venv/bin/python -B -m research.exterior.experiment --deep --write /tmp/transfer.csv
.venv/bin/python -B research/exterior/crosscheck.py
.venv/bin/python -B research/exterior/reference.py --convergence > /tmp/radial.csv
.venv/bin/python -B -m research.exterior.figure /tmp/observer.png
~~~

Use [requirements.txt](requirements.txt) for the faster run without mpmath. Its optional reference test skips when mpmath is absent. The tests compare complex entries numerically because the last printed decimal can depend on the machine. For a receiver example see [the fitting instructions](DELAY.md#try-the-receiver).

[Sources and related projects](SOURCES.md) · [Local surface model](../boundary/MODEL.md) · [Earlier finite pulses](../causal/) · [Project overview](../../README.md)

This note, software and checks were developed with AI assistance. Independent implementations here are computational cross-checks, without external peer review.
