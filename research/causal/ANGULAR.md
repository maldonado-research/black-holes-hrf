# One angular measurement separates two synthetic clocks

**13 December 2026 · Scalar surface model · No event data**

A receiver that resolves latitude can deliberately attenuate selected directions before summing reflected power. In the [rotating scalar example](../boundary/MODEL.md), one such sum at one detuning separates the two specified clocks for **every** nonzero incident pattern. The price is angular access at the surface and a calibrated measurement of total incident power. The [earlier ambiguity](../boundary/README.md) for unweighted reflected power still applies.

## Measurement and result

Take $x=\cos^2\theta$, $q=|\omega-m\Omega|$ at fixed $m$, and the same incident flux probability measure $\mu_q$ as in the boundary example. Measure

$$
S_W(q)=\frac{\int W(x)|O_q|^2 H\,du}{\int |I_q|^2 H\,du}
=\int W(x)|r|^2\,d\mu_q,\qquad u=\cos\theta,\quad H=N\sqrt{\Sigma}.
$$

Only the **outgoing** power is weighted. Neither the unknown incident angular pattern nor its shape at another frequency is required. Choose either of the following power transmissions, both in $(0,1]$ on $[0,1]$.

* At $q=0.626$ use $W=1-0.620x+0.255x^2$.
* At $q=0.730$ use $W=0.949+0.051x$.

Hold the geometry and dimensionless material $(y,d,j)=(1/4,1/20,1/40)$ fixed. Stipulate $s=K=1$ and $\omega_0=\tau$, with $\tau_0=1.3802695723157803$ and $\tau_1=\ln4$. Allow both the center $N\tau$ and detuning $q$ to vary by multiplicative factors in $[1-e,1+e]$, independently, including different admissible settings under the two hypotheses. This covers common errors too. All frequencies use the mass units of the example.

| $q$ | $e$ per factor | $S_W$ for $\tau_0$ | $S_W$ for $\tau_1$ | Threshold | Absolute readout tolerance |
|---|---|---|---|---|---|
| 0.626 | 0 | < 0.17430 | > 0.17950 | 0.17690 | 0.00260 |
| 0.626 | 0.02% | < 0.17531 | > 0.17759 | 0.17645 | 0.00114 |
| 0.730 | 0 | > 0.31837 | < 0.31769 | 0.31803 | 0.00034 |
| 0.730 | 0.02% | > 0.31806 | < 0.31790 | 0.31798 | 0.00008 |

The threshold is the midpoint of two strict bounds. Even an additive error equal to the listed half-gap cannot reverse the decision. The direction reverses between the two probes. The choices arose from synthetic exploration. These tolerances are deterministic design allowances, with no statistical coverage implied.

## Why this works

Write $z=(N\tau/q)^2$ after scale adjustments. The local power is

$$
P(z)=\frac9{25}-\frac{416}{250000}
\frac{z}{(z-1)^2+(49/10000)z}.
$$

Its derivative has the sign of $z-1$. Throughout the error boxes $z>1$ for the first probe and $z<1$ for the second. Thus for both probes the hardest $\tau_0$ bound uses the largest allowed center-to-detuning ratio, and the hardest $\tau_1$ bound uses the smallest. The latitude dependence of $W$ compensates for the spread of the local line. This compensation gives a uniform pointwise gap, which survives integration against any probability measure, even different ones for each clock. This covers any angular cutoff, coherent interference, and frequency-dependent illumination. No causal source restriction is needed.

[angular.py](angular.py) checks those inequalities by exact rational arithmetic. Write $z=U/V$ where $V=\Sigma$ and $U=(\Sigma N^2)(\tau/q)^2$ with the chosen scale factors. The [geometry](../boundary/MODEL.md) makes $V$ affine and $U$ quadratic in $x$. The script checks positivity and the sign of $U-V$ at both extremes of each ratio interval, enclosing $\ln4$ by the [bounded series](../boundary/certify.py). Multiplication of $WP(z)-h$ by the positive $(U-V)^2+(49/10000)UV$ gives a polynomial of degree at most six for any bound $h$.

For a polynomial $\sum_j a_j x^j$ of degree $n$, the Bernstein coefficients on the unit interval are $b_i=\sum_{j\le i}a_j\binom{i}{j}/\binom{n}{j}$. The Bernstein basis forms nonnegative weights summing to one. Strictly positive coefficients therefore suffice after choosing the desired sign. If needed, repeated midpoint averaging gives exact coefficients on both half intervals. Every cell must pass. An unresolved cell alone would be inconclusive. This adapts the continuous-domain check in [the spectral dual certificate](https://github.com/maldonado-research/Millennium-Prize-Problems/blob/ef7de905cfd5d50114601c6a39d0af5fc0f6029a/docs/SPECTRAL_DUAL_CERTIFICATES.md).

## Where separation fails

**Scale errors.** At $e=0.04\%$, raise the center and lower the detuning for $\tau_0$ and do the reverse for $\tau_1$. For each hypothesis the script verifies strict brackets for the following common scores.

| Probe | Common score | Latitude $x$ below score | Latitude $x$ above score |
|---|---|---|---|
| 0.626 | 0.1760 | 0 | 1/2 |
| 0.730 | 0.3179 | 1 | 1/2 |

Continuity gives the same signs in small disjoint neighborhoods, including just inside the pole. Smooth nonzero incident fields supported there can be mixed in power to reach the target exactly. This proves overlap for each single measurement with unrestricted illumination and differential errors. It does not give a simultaneous two-probe match, a minimum angular cutoff, or the sharp critical uncertainty.

**Free gain.** Since $P\ge1/49$ and $W>0$, a free positive gain can match any positive single reading under either hypothesis. With fractional gain error at most $\rho<1$ and additive error at most $\epsilon$, let $U_s$ be the smaller class's upper bound and $L_s$ the larger class's lower bound. Separation survives if
$$
\rho(U_s+L_s)+2\epsilon\le L_s-U_s.
$$
Use the midpoint of $(1+\rho)U_s$ and $(1-\rho)L_s$. For the first probe with 0.02% scale errors, a 0.5% gain allowance still permits $\epsilon=0.00025$.

## What if both hypotheses share a source?

A [fixed-source control in HDblast](https://github.com/maldonado-research/HDblast/tree/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_TENSOR_ECHO_20261212) suggests another use for the bound. At $q=0.626$, the nominal pointwise inequalities imply $P_1(x)-P_0(x)>0.0052/W(x)\ge0.0052$. With identical incident intensity measures, even the **unweighted** reflected fractions must then differ by more than 0.0052. The two fitted illuminations in the [exact match](PROOF.md) must differ.

More generally let $\delta$ be the total variation distance between the two hypotheses' incident intensity measures at this one frequency. This differs from the [within-source change between frequencies](BUDGET.md). Since the oscillation of local power is bounded by $416/1225$, adding and subtracting the average of $P_0$ against the second measure gives

$$
\int P_1\,d\mu_1-\int P_0\,d\mu_0>0.0052-(416/1225)\delta .
$$

In particular, an exact match requires $\delta>0.0153125$. This is a lower bound on the source change needed to hide the response. It gives a pairwise separation under a shared-source constraint, not a universal threshold when the common source is unknown. With the 0.02% per-factor allowance replace 0.0052 by 0.00228.

## Cancel a common unknown gain

The opposite orderings let us use two readings even with an unknown common multiplicative gain. Suppose each power is normalized by its own incident power up to positive factors $g_a,g_b$. At 0.02% scale error per factor as above, define the readout ratio

$$
R=\frac{g_a S_W(0.626)}{g_b S_W(0.730)}
$$

using each probe's specified mask. For $0.994\le g_a/g_b\le1.006$ and no additive errors, the exact bounds give

$$
R_0 < 1.006\frac{0.17531}{0.31806}
< 0.5549 <
0.994\frac{0.17759}{0.31790} < R_1 .
$$

The individual gains can be arbitrarily large or small. The ratio still requires relative calibration, including the relative incident spectrum, and nonzero inputs at both frequencies. Arbitrary independent gains destroy this conclusion. This comparison uses a different second probe from the unweighted two-pulse example.

**Physical scope.** The clock relation is assumed. A free $K$ restores the [scale ambiguity](../boundary/README.md). A gravitational waveform, propagation to a distant detector, angular access and incident calibration have yet to be established. This is a conditional discrimination result for two synthetic designs.

## Reproduce from the repository root

~~~bash
python3 -B research/causal/angular.py
python3 -B -m unittest research.causal.test_angular -v
~~~

The standard-library tests include a direct complex-port comparison and failure controls for the error and angular assumptions.
