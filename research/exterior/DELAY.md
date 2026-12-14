# Distinguishing two responses with unknown arrival time

The following results concern the [stored response matrices](transfer.csv). The entries are exact decimals for this calculation. Their accuracy as a representation of the [scalar scattering problem](METHOD.md) is a separate numerical question.

## Observation and competing fit

Every entry is an outgoing complex field at $u=0.4$ for a unit spherical input of one degree. Fix the background, surface, material parameters other than the clock, azimuthal index $m=2$, viewing direction, phase reference and probe frequencies. Write $A$ for the response under clock 0 and $B$ for clock 1. Use $n$ equally spaced probes and $d$ source coefficients. The two designs have $(n,d)=(4,2),(6,3)$. They select the central four or all six rows respectively and the first $d$ input degrees in each model.

Assume a flat incident spectrum across the probes, or divide by a known nonzero complex envelope before taking all norms. A fixed vector $x\in\mathbb C^d$ gives the spherical angular profile at infinity. It includes the overall complex gain. Each candidate can fit its own vector and arrival time. With spacing $\Delta q=0.024$, time translation multiplies row $j=0,\ldots,n-1$ by $z^j$, $z=e^{i\Delta q\,t}$, up to a common phase absorbed in the vector. Only the relative translation matters. Delays are indistinguishable modulo $2\pi/\Delta q$. Uneven probe spacing and unbounded arrival uncertainty would require a different proof.

Write $D(z)=\operatorname{diag}(1,z,\ldots,z^{n-1})$. Define the worst-case relative error of a competing fit by

$$
g=\min_{|z|=1}\min_{x\ne0,\,y}
\frac{\|D(z)Ax-By\|_2}{\|Ax\|_2}.
$$

For full column rank responses let $Q_A,Q_B$ be orthonormal column bases. Projecting away the competitor shows that $g$ is the minimum over $z$ of

$$
\sigma_{\min}\big[(I-Q_B Q_B^\dagger)D(z)Q_A\big]
=\sqrt{1-\|Q_B^\dagger D(z)Q_A\|_2^2}.
$$

This is the sine of the smallest principal angle at the chosen shift. Taking the adjoint and replacing $z$ by its conjugate proves symmetry between the clocks. A positive $g$ separates every allowed nonzero source from any competing fit.

## An exact check over the whole circle

For a proposed lower bound $\gamma$, form

$$
H_\gamma(z)=
\begin{pmatrix}
(1-\gamma^2)A^\dagger A & A^\dagger D(z)^\dagger B\\
B^\dagger D(z)A & B^\dagger B
\end{pmatrix}.
$$

Its quadratic form on $(x,-y)$ is the squared numerator minus $\gamma^2$ times the squared denominator. Thus strict positivity for every $z$ suffices. Compactness gives a strict margin. A negative determinant at even one $z$ gives a negative direction and proves $g<\gamma$ since the lower block is positive definite.

[delay.py](delay.py) scales the data by $10^{12}$ and clears positive rational denominators. Entries are Laurent polynomials with Gaussian integer coefficients. The determinant sums signed permutations, grouping partial sums by their sets of used columns.

1. Check all leading principal minors at $z=1$. A continuous Hermitian matrix starting positive definite stays positive definite on a connected circle if the determinant never vanishes, since no eigenvalue can cross zero.
2. Let $h$ be the largest absolute exponent in the determinant. Substitute $z=\pm(1+it)/(1-it)$ on $-1\le t\le1$. The two arcs cover the circle. Multiplying by $(1+t^2)^h$ gives real polynomials, since a term $z^k$ becomes $(\pm1)^k(1+it)^{h+k}(1-it)^{h-k}$. Imaginary coefficients must cancel exactly.
3. Set $t=2s-1$ and apply the [Bernstein positivity test](../causal/angular.py) on $0\le s\le1$. Positive coefficients suffice. Split remaining intervals at their midpoints. An unresolved cell would invalidate the certificate.
4. Repeat at the proposed upper threshold and evaluate the determinant at the indicated rational $t$ on the positive chart. The sign is strictly negative. Check $A^\dagger A-f^2I$ and $B^\dagger B-f^2I$ separately by leading minors to prove each singular value floor $f$.

| $n,d$ | Strict lower bound | Strict upper bound | Upper witness $t$ | Cells on the two arcs | Floor $f$ |
|---|---:|---:|---:|---:|---:|
| 4, 2 | 0.003498 | 0.003499 | 0.001414 | 13, 1 | 0.33 |
| 6, 3 | 0.000704 | 0.000705 | 0.002592 | 14, 1 | 0.051 |

These are unweighted complex Euclidean residuals. A different spectral weighting changes the margins. Numerical orthogonal projections give minima near relative times $0.118M$ and $0.216M$. The proof does not assume a local minimum is global.

**When exact matches return.** For $n<2d$, two full-rank $d$-dimensional ranges in $\mathbb C^n$ intersect in dimension at least $2d-n$. This also holds after a diagonal phase shift. The script checks full rank after **any single row deletion** from either successful design and when all three input degrees are allowed at the central four frequencies. Consequently a nonzero common observation exists in each of these controls, even at zero shift. With one direction and just one frequency a free complex gain already suffices to match any nonzero reading of a nonzero response row.

## Robustness and short pulses

The distance from a nominal true vector $v$ to the competing family is at least $g\|v\|$. Perturb it by less than $g\|v\|/2$ and the nearest nominal family remains the correct one by the triangle inequality. This gives a deterministic budget for the **combined** error. It assumes the best fit over the continuous phase and all complex coefficients. It implies no probability of detection.

A short pulse provides one sufficient source model. Let the incident positive-$m$ field have a fixed angular vector multiplying a carrier at the midpoint frequency with a real nonnegative integrable envelope supported in an interval of length $T$ in incoming time at infinity. For a real scalar include the conjugate sector. Normalize the nonzero integral into the source vector. Treat the normalized envelope as a probability density with mean time $\mu$. Fit that mean as an arrival shift. The remaining factor at detuning $q$ is $F(q)=\mathbb E\exp[i(q-q_c)(t-\mu)]$ with $q_c=0.638$. The linear term averages to zero. The absolute Taylor remainder and the variance bound for a variable in an interval give

$$
|F(q)-1|\le\tfrac12(q-q_c)^2\operatorname{Var}(t)
\le e=\frac{(q_{\max}-q_{\min})^2 T^2}{32}.
$$

This allows different nonnegative envelopes for the two candidates. It is a statement about spectral samples of the prescribed input and the stationary transfer. Using those samples for a causal time evolution would require a stable scattering solution and access to the response including its tail. A time window on the received data is a different operation.

Suppose every complex response entry differs from the stored one in modulus by at most $\delta$. Then the error matrix has operator norm at most $\sqrt{nd}\,\delta$. Allow another additive error of norm at most $\rho\|v\|$, where $v$ is the nominal flat-spectrum response. After the mean arrival shift, a sufficient condition is

$$
e+(1+e)\sqrt{nd}\,\delta/f+\rho<\gamma/2 .
$$

The script verifies the following examples with rational inequalities. The entry allowance is an assumption for this sensitivity calculation. The convergence tests do not certify it for the continuum.

| Frequencies | Duration at most | Pulse error $e$ | Entry allowance $\delta$ | Further error $\rho$ |
|---|---:|---:|---:|---:|
| 4 | $3M$ | 0.001458 | $10^{-7}$ | 0.00020 |
| 6 | $0.8M$ | 0.000288 | $10^{-7}$ | 0.00005 |

A known clock scale and relative calibration are essential. Additional row-wise gain or phase errors also spend the budget. The pulse examples restrict the shape of an incoming source and have no inferred astrophysical durations.

## Why finite support alone fails

Allow each clock to fit its own complex envelope. Choose angular vectors giving nonzero rows $a=Ax$, $b=By$ at every probe. The first columns in the table suffice. Choose envelope samples $b$ under the first clock and $a$ under the second. The two predictions now equal the same nonzero componentwise product $a_j b_j$.

Any such finite list is possible even in an arbitrarily short open time interval if amplitude and cancellation are unrestricted. Place $n$ narrow translated copies of a smooth pulse inside it, equally spaced by $h$ so that all $e^{i\omega_j h}$ are distinct. A sufficiently narrow pulse has nonzero transform at all the probes. Divide out its known transform and the common translation phase. The remaining linear interpolation matrix is Vandermonde and invertible. Its solution can require enormous amplitudes. This counterexample allows signed or complex coefficients, and does not settle a source problem with an energy bound. It also does not give a match across an open band.

## Try the receiver

[fit.py](fit.py) projects onto each delayed response space. For fixed data the projected power is a finite trigonometric polynomial in the phase step. The numerical code takes candidate phases from roots of its derivative and reevaluates residuals directly. Ill-conditioned roots can affect numerical fits. The exact certificate uses no numerical root finder.

~~~python
import numpy as np
from research.exterior.experiment import read
from research.exterior.fit import fit

a, b = read()[1:5, :, :2].transpose(1, 0, 2)
observed = np.exp(.54j*np.arange(4)) * (a @ np.ones(2))
for candidate in (a, b):
    error, phase_step, source = fit(observed, candidate)
    print(error, phase_step)
~~~

This synthetic input gives negligible residual for the generating clock and about 0.01952 for its competitor. A single input can be easier to distinguish than the worst case.
