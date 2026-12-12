# Can a surface resonance distinguish two candidate clocks?

**12 December 2026 · Exploratory methods note · Synthetic scalar waves only**

A resonance can supply a second measurement only if we know enough about how the wave reaches the surface. In the rotating example below, **three angular modes can hide the difference between two candidate values at every frequency**. Even smoothly varying the mixture suffices. Holding the angular pattern fixed across just two selected frequencies reverses that conclusion in the same model. Admitting one more mode defeats that particular two-frequency test.

Imagine shining waves on a rotating object. Different latitudes see different local frequencies. An observer who measures just the total reflected power could mistake a change in the illuminated latitudes for a change in the object's resonance. The calculation asks how much that uncertainty matters.

![Two angular modes leave a narrow power gap. Three modes allow overlapping ranges and smoothly matched reflected power.](comparison.png)

## What the calculation actually tests

The archived v71 copy model has $s=\tau t_{\mathrm{DW}}$ and physical copy delay $s/2$. A delay alone allows changes in $\tau$ to be absorbed by the unknown time $t_{\mathrm{DW}}$. We **stipulate** a second clock, a proper oscillator frequency $\omega_0=K/t_{\mathrm{DW}}$. No derivation from quantum gravity or the archived waveform fixes this relation. The dimensionless $K$ includes whatever conversion connects the chosen coordinate time to the proper oscillator. If $K$ is free, rescaling $(\tau,t_{\mathrm{DW}},K)$ to $(c\tau,t_{\mathrm{DW}}/c,K/c)$ preserves both observables. That failure comes before any angular effects.

For a deliberately favorable comparison we fix $K=s=1$ in mass units, the geometry, material and frequency calibration. We compare the [historical v72 benchmark](../v72/GW250114_V72_math_summary.json) $\tau_0=1.3802695723157803$ against $\tau_1=\ln 4$. These labels designate two design points. The experiment measures the normalized fraction $P(q)$ of incident surface power reflected into **all** directions at angular detuning $q=|\omega-m\Omega|$. Each hypothesis may fit its own illumination. The three incident modes are ordinary scalar spherical harmonics with $m=2$ and $\ell=2,3,4$. A real field includes the conjugate sector.

| Allowed illumination | Result in this example | Evidence |
|---|---|---|
| Only $\ell=2,3$, arbitrary mixture | At $q=0.6526$ the power intervals are separated by more than $0.0001$. | Parity and bounded integrals |
| $\ell=2,3,4$, mixture can vary smoothly with frequency | Identical power spectra are possible for all $q>0$. | Interval proof on the full axis and explicit coherent construction |
| Same three modes, one pattern at both probes | $0.57P(0.626)+0.43P(0.662)$ is below $0.15505$ for $\tau_0$ and above $0.15525$ for $\tau_1$. | Positive definite quadratic forms |
| Slightly changing pattern | At threshold $0.15515$ the sign survives a bounded change in angular illumination and readout error. | [Error budget](PROOF.md#how-much-change-is-allowed) |
| Fixed pattern with $\ell=2,3,4,5$ | Both selected powers can coincide. | Certified intersection of two line segments |

The frequencies, material and weights were chosen during synthetic exploration. The two-mode gap was found by scanning frequencies. It shrinks from about $0.000174$ at $0.6526$ to $0.00000256$ at $0.6525$. The displayed figures are dimensionless in $G=c_{\mathrm{light}}=M=1$. None is a measured precision, detection threshold or claim about a frequency in Hz.

## Why the distinction matters

The example isolates an assumption that a physical waveform calculation would have to justify. A fixed angular pattern can make two candidate clocks look distinguishable. Smoothness alone cannot justify treating that pattern as fixed. The overlapping spectra concern unresolved power. They need not match phase, individual outgoing modes, a common source waveform or detector strain. The model describes a timelike test surface outside a Kerr horizon. It supplies no evidence for a real surface, a particular value of $\tau$, HRF, quantization or any event-level signal.

* [Boundary law and energy accounting](MODEL.md) derives a causal passive port, shows how negative Killing energy can enter the surface, and gives controls for hidden phase, missing modes and clock uncertainty.
* [Proof and numerical certificate](PROOF.md) gives the inequalities, the smooth construction, and a general result for frequency-independent illumination.
* [Next experiment and decision rules](NEXT.md) describes what would make the assumptions testable.

## Reproduce

From the repository root, use a Python 3.12 virtual environment with the existing [pinned requirements](../v72/requirements.txt). Only the figure needs Matplotlib. The integer certificate needs only the Python standard library.

~~~bash
python3 tools/verify_release.py
python3 research/boundary/certify.py
python3 research/boundary/pair.py
.venv/bin/python -B -m unittest discover -s research/boundary -v
.venv/bin/python -B research/boundary/response.py
.venv/bin/python -B research/boundary/modes.py
.venv/bin/python -B research/boundary/match.py
~~~

To create the environment if needed, run `python3 -m venv .venv` and `.venv/bin/python -m pip install -r research/v72/requirements.txt`. To regenerate the figure, run `.venv/bin/python -B research/boundary/figure.py` in a scratch copy. It writes comparison.png beside the script.

Expected checks include 18 unit tests here, separate from the v72 self-tests. The certificate reports 625 terminal intervals at maximum depth 12. The constructive example samples 1,501 frequencies from 0.01 to 30 and checks power agreement to within $2\times10^{-14}$. Floating point last digits can vary by platform. The sampled agreement illustrates the proof.

## Provenance and scope

This standalone GitHub addendum follows the [v72 observable candidates](../v72/GW250114_V72_OBSERVABLE_COMPLETION_CANDIDATES.csv), the [next-analysis protocol](../../release/v5.3/NEXT_ANALYSIS_PROTOCOL_DRAFT.md) and the file GW250114_V71_GENERATIVE_WAVEFORM_CONTRACT.md inside the [preserved master ZIP](../../release/v5.3/GW250114_MASTER_PROGRESS_BUNDLE_v72.zip). The published [Zenodo v5.3 archive](https://zenodo.org/records/22400638) predates this work. Cite this addendum by its Git commit separately from the archive.

The derivations, scripts and computational cross-checks were developed with AI assistance. They have not undergone independent scientific peer review or a current literature review. No novelty claim is made. No strain, posterior samples or private files enter these calculations.
