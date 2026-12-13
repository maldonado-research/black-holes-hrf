# How far can a finite source move between two frequencies?

**13 December 2026 · synthetic scalar model**

At the two probes in the [angular calculation](../boundary/PROOF.md#how-much-change-is-allowed), a source with $B/m_0\le2$ and $T\le0.05$ keeps the three-mode score separated. The proof below gives the exact cost of changing the **direction of a complex field** up to phase. The resulting power-score test is sufficient and can be conservative. In particular, exceeding its budget does not prove that the two power pairs can coincide.

## Source and observable

Use flux-orthonormal angular coordinates and a common time origin. Assume a complex source
$$
a(q)=\int_0^T f(t)e^{iqt}\,dt,\qquad
\int_0^T\|f(t)\|\,dt\le B,\qquad
\|a(q_a)\|,\|a(q_b)\|\ge m_0>0.
$$
Here $q_b>q_a$, $T>0$, and the norm is induced by the [surface flux weight](../boundary/MODEL.md#what-is-collected). Only the two normalized angular powers will be read out. The sample phases are free. Impose the same bounds under both hypotheses, allowing different sources. No spectral floor between the probes, real-vector constraint, bandwidth limit or exterior dynamics is imposed.

Let $x,y$ be the respective unit field vectors, and write
$$
r=|x^\dagger y|=\cos\theta,\qquad h=\sin\theta,\qquad 0\le\theta\le\pi/2.
$$
Then the total variation $\delta$ between their normalized angular intensities is at most $h$. Indeed $xx^\dagger-yy^\dagger$ has nonzero eigenvalues $+h,-h$ when $h>0$, by its zero trace and squared Hilbert–Schmidt norm $\operatorname{tr}[(xx^\dagger-yy^\dagger)^2]=2h^2$. Its angular diagonal is $h$ times the difference of two unit-mass intensities. Integrating the absolute difference and dividing by two proves the bound. When $h=0$ the intensities agree. Phase changes can give $\delta<h$.

## Sharp ratio for a specified pair of directions

Define
$$
D=(q_b-q_a)T,\quad d=\min(D/2,\pi/2),\quad c=\cos d,\quad
\rho_*=\frac{r}{1+h},\quad \rho=\max(c,\rho_*).
$$
For $h>0$ the infimum of $(B/m_0)^2$ is
$$
R_{\min}=\frac{2(1-r\rho)}{1-\rho^2}
=\begin{cases}
1+h & h\le (1-c^2)/(1+c^2),\\
2(1-rc)/(1-c^2) & \text{otherwise}.
\end{cases}
$$
For $h=0$ the infimum is one. Ratios below one are impossible by the triangle inequality.

### Lower bound

Let $C=\int\|f\|dt$, take probability density $p=\|f\|/C$, and define
$$
g=e^{iq_at}f/\|f\|,\qquad z=e^{i(q_b-q_a)(t-T/2)},\qquad
\mu=E_p z,\quad w=|\mu|.
$$
The value of $g$ on zero-density sets is immaterial. Write $u=C E_p g$ and $v=C E_p(zg)$, the two outputs after a harmless phase shift. The phase arc gives $w\ge c$ by taking real parts for $D\le\pi$. If $w=1$ the phase is constant almost surely, forcing $h=0$.

For $w<1$, project $C g$ onto the time functions $1,\bar z$ component by component. Its projection is $\alpha+\beta\bar z$ where
$$
\alpha=\frac{u-\bar\mu v}{1-w^2},\qquad
\beta=\frac{v-\mu u}{1-w^2}.
$$
The squared norm of the projection cannot exceed $C^2$. Hence
$$
B^2\ge C^2\ge
\frac{\|u\|^2+\|v\|^2-2\Re(\bar\mu\,u^\dagger v)}{1-w^2}
\ge m_0^2 \frac{2(1-rw)}{1-w^2}.
$$
The last step uses $(\|u\|-\|v\|)^2\ge0$ and $\|u\|\|v\|\ge m_0^2$. The derivative in $w$ has the sign of $2w-r(1+w^2)$, giving the minimum at $\rho$ above.

### Attainment and the distinction between pulses and densities

Choose phases and amplitudes so $u=m_0x$, $v=m_0y$, $x^\dagger y=r$. For $h>0$ put $\eta=\arccos\rho$. Use two vector impulses at $T/2\pm\eta/(q_b-q_a)$. After multiplying their areas by the respective carrier phases $e^{iq_at}$, the two coefficients are
$$
b_-=\frac{e^{i\eta}u-v}{2i\sin\eta},\qquad
b_+=\frac{v-e^{-i\eta}u}{2i\sin\eta}.
$$
They satisfy $b_-+b_+=u$ and $e^{-i\eta}b_-+e^{i\eta}b_+=v$. Their norms are equal and sum to $m_0\sqrt{R_{\min}}$.

For integrable sources, replace the impulses by disjoint unit-area boxes inside the window and solve the two linear Fourier equations again. As their widths shrink the response matrix tends to the invertible impulse matrix. Exact ray matching is possible with any strictly positive budget slack. For $h=0$ a single narrow box aligned with $x$ approaches the infimum by scaling its smaller sample magnitude to $m_0$.

If $D\le 2\arccos\rho_*$ and $h>0$, equality would require endpoint support since $\Re E_p z>\cos(D/2)$ for a density. For $h=0$, exact cost $m_0$ would require $g$ and $zg$ both constant almost surely, impossible for a density at distinct frequencies. These are infima.

If $D>2\arccos\rho_*$ and $h>0$, an ordinary density attains the minimum. Choose a symmetric density $p$ about $T/2$ with $E_p z=\rho_*$. Mix a narrow central box with symmetric boxes at phases just beyond $\pm\arccos\rho_*$ to bracket this real mean. Use the coefficients above with $\mu=\rho_*$ in
$$
f(t)=e^{-iq_at}p(t)(\alpha+\beta\bar z).
$$
Since $r(1+\rho_*^2)=2\rho_*$, one has $\alpha^\dagger\beta=0$. The bracket has constant norm, making the cost equal the projection bound.

## Consequence for the three-mode score

Write $R=(B/m_0)^2\ge1$. For any duration $h\le\min(1,R-1)$. For $c>0$ and $R>2/(1+c^2)$ the sharper short-window result is
$$
h\le\sqrt{1-\left[\max\left(0,\frac{1-R(1-c^2)/2}{c}\right)\right]^2}.
$$
These follow by inverting the two branches of $R_{\min}$. They are sharp in the closure of the allowed rays. At $B=m_0$ the integrable class is empty for distinct probes.

For the [fixed synthetic parameters](../boundary/README.md), $L=4$, $q_a=0.626$, $q_b=0.662$, define $S=0.57P(q_a)+0.43P(q_b)$. The [certified threshold](../boundary/PROOF.md#how-much-change-is-allowed) is $0.15515$ if
$$
0.0559\delta+0.57\epsilon_a+0.43\epsilon_b<0.00010,
$$
with $\epsilon_a,\epsilon_b$ absolute power errors. The following two choices suffice.

* For any duration, $1<B/m_0\le\sqrt{1.0017}$ gives $\delta\le0.0017$ and permits weighted error below $0.00000497$.
* For $1<B/m_0\le2$ and $T\le0.05$, use the larger window and budget. Then $d=0.0009$ and $R=4$. The inverse formula, $2(1-\cos d)=2\sin^2 d/(1+\cos d)\ge\sin^2 d$, $\sin d\le d$, $\cos d\ge1-d^2/2$ give
$$
h^2\le 2(1-r)\le \frac{3d^2}{1-d^2/2}<0.00156^2.
$$
  The permitted weighted error is below $0.000012796$. The [tests](test_budget.py) check the final arithmetic with rational numbers.

Both examples concern a prescribed scalar source in the time units of the model. For a longer window the [two-probe construction](TWO_PROBES.md) provides explicit matching sources. At $L=5$ even a [fixed angular pattern](../boundary/PROOF.md#4-a-fourth-mode-defeats-both-selected-powers) can defeat this pair of probes. The rate bounds do not establish a source model for gravitational radiation or a measurement of a horizon parameter.

Run from the repository root with Python and NumPy.

```sh
python research/causal/budget.py
python -m unittest research.causal.test_budget
```
