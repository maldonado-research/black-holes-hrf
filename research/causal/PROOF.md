# A sharp angular cutoff for a compact source

**13 December 2026 · Computer-assisted mathematical result in a scalar model**

## Statement and experiment

Use the [rotating boundary example](../boundary/MODEL.md) with $m=2$, $M=1$, $a=0.7$, $R=2.4$, $\Omega=2aR/[(R^2+a^2)^2-a^2(R^2+a^2-2R)]$ and the stipulated clock conversion $s=K=1$. Fix the two values $\tau_0=1.3802695723157803$ and $\tau_1=\ln 4$ and dimensionless material parameters $y=1/4$, $d=1/20$, $j=1/40$. Allow each candidate to use a different, nonzero incident history in the same duration window $[0,T]$, $T>0$. A complex field describes one azimuthal sector, with its conjugate supplied for a real wave. On the comparison band use positive detuning $q=\omega-m\Omega$ in the corotating frame. When transforming a time history, extend $q$ as a signed variable. Replacing it by its absolute value in the polynomial factors would invalidate the argument.

Use ordinary scalar harmonics from $\ell=2$ through $\ell=L$ as **incident** coordinates and collect all outgoing angles. With $u=\cos\theta$ and $x=u^2$ the incident field after removing $e^{2i\phi}$ is

$$
I(q,u)=(1-u^2) f(q,u),\qquad
f(q,u)=\sum_{k=0}^{L-2} a_k(q)u^k,\qquad
a_k(q)=\int_0^T g_k(t)e^{iqt}\,dt .
$$

The coefficients $g_k$ are integrable. The lower bound also allows finite complex measures. The allowed polynomials follow from the derivatives of the Legendre polynomials. The outgoing field is $O=r I$. Write $\langle I,O\rangle=\int_{-1}^1\overline I O\,H\,du$ for the angular flux inner product. We omit the same positive constant on both sides.

**Theorem.** For $L\le6$ the two candidates cannot have identical reflected fractions $\|O\|^2/\|I\|^2$ on any open frequency interval where the fractions are defined. For $L\ge7$ there exist compactly supported integrable sources that agree for every real frequency in **all three** entries $\|I\|^2$, $\|O\|^2$, $\langle I,O\rangle$. Their common incident power is strictly positive on the real axis. This is equality of an integrated Gram matrix, weaker than equality of the angular fields.

Here $L=7$ allows six consecutive angular degrees, including both parities. The value depends on the geometry, material and observation rule. A constraint on duration alone differs from a prescribed bound on integrated source strength relative to in-band amplitude.

## 1. Why exact agreement forces a polynomial factor

Put $D=R^2+a^2x$, $B_R=R^2+a^2$, and

$$
P=D[1-\Omega^2 B_R(1-x)]-2R[1-a\Omega(1-x)]^2,
\qquad N^2=P/D,\qquad H=\sqrt P,\qquad z_i=\tau_i^2P/D.
$$

For the chosen parameters $P=P_0+P_1 x+P_2 x^2$ has positive coefficients, $P_1D_0>P_0D_1$ and $P(-D_0/D_1)<0$ for $D=D_0+D_1x$. These rational checks in [cutoff.py](cutoff.py) give a strictly increasing $P/D$ on $[0,1]$, no common root and nonzero $P_2$.

Let $b=d+j/(1+y)=0.07$, $r_\infty=(1-y)/(1+y)$ and $J=2j/(1+y)^2$. With $w=q^2$ the complex reflection law and power are

$$
r_i=r_\infty+\frac{\mathrm{i}J q\sqrt{z_i}}{z_i-w-\mathrm{i}b q\sqrt{z_i}},
\qquad |r_i|^2=r_\infty^2-C\,\frac{w z_i}{(w-z_i)^2+b^2wz_i},
\quad C=2r_\infty J b-J^2>0 .
$$

For complex continuation, write $f=E(q,x)+u\,V(q,x)$ and $F^\#(q,x)=\overline{F(\bar q,\bar x)}$. The even part of the incident intensity after removing $(1-x)^2$ is

$$
Q_i(q,x)=E_i E_i^\#+x V_i V_i^\# .
$$

Its coefficients are entire in $q$ by compact time support. Its degree in $x$ is at most $L-2$. Opposite parities integrate to zero against any even kernel. In $x$ coordinates use weight $W(x)=\sqrt{P}(1-x)^2/\sqrt x$. Define the entire normalizer $Z_i=\int_0^1 W Q_i\,dx$ and

$$
F_i(q)=\int_0^1 W(x)Q_i(q,x)\,
\frac{q^2 z_i}{(q^2-z_i)^2+b^2 q^2 z_i}\,dx .
$$

On the real axis equality of the fractions implies $F_0 Z_1=F_1 Z_0$. The continuation uses this identity, without dividing by possibly vanishing normalizers.

**Jump across a unique part of a cut.** Let $\lambda=1-b^2/2+\mathrm{i}b\sqrt{1-b^2/4}$. The denominator factors as $(q^2-\lambda z_i)(q^2-\bar\lambda z_i)$. The integrated functions are holomorphic away from four finite radial segments per candidate, swept out by $q=\pm\sqrt{\lambda}\,\tau_i N(x)$ and their conjugates. Their joint complement is connected. Equality on a real open interval therefore extends throughout that complement. Each candidate has an open piece of each segment outside its competitor's segment because the distinct positive clocks scale both endpoints.

On such a piece the other integral is analytic across the segment. Avoid the isolated zeros of the other normalizer, which is nonzero as an entire function since the incident history is nontrivial. At an interior point use $\zeta=\sqrt\lambda\,\tau_i N(x)$ as local coordinate. Its derivative is nonzero. The only singular part has the form $\int A(q,\zeta)/(q-\zeta)\,d\zeta$. Subtract $A(q,q)$ from the numerator. The remainder extends across the segment and the constant term gives a logarithm with jump $\pm2\pi\mathrm{i} A(q,q)$. The weight, Jacobian, numerator $q^2z_i$ and other pole factors are nonvanishing there. Vanishing jump thus forces $Q_i(q,x(q))=0$ on that open piece. This argument uses local analytic branches away from the integration endpoints.

**From one moving root to two.** Divide $Q_i$ in the variable $x$ over meromorphic functions of $q$ by

$$
P(x)-tD(x),\qquad t=q^2/(\lambda\tau_i^2).
$$

Its $x$-discriminant is $d_*(t)=(P_1-tD_1)^2-4P_2(P_0-tD_0)$. The discriminant of this quadratic in $t$ is $16P_2D_1^2P(-D_0/D_1)<0$. Thus $d_*(q^2/(\lambda\tau_i^2))$ has four simple zeros and cannot be a global meromorphic square. A nonzero linear remainder vanishing on the arc would express the chosen root as a meromorphic quotient. Substitution and the identity theorem would give a global meromorphic root, which is impossible by the discriminant. A constant remainder vanishing on the arc is identically zero as well.

Apply the same argument to the conjugate segment. The two quadratics are coprime since $P,D$ have no common zero and $\lambda\ne\bar\lambda$. Consequently

$$
K_i(q,x)=(wD-\lambda\tau_i^2P)(wD-\bar\lambda\tau_i^2P)
$$

divides $Q_i$ over that field. It has degree four in $x$. A zero $Q_i$ is excluded by nonzero illumination. This rules out $L\le5$.

**The degree-four exception.** For $L=6$, necessarily $Q_i=c_i(q) K_i$. Inserting this form cancels $c_i$ and makes the normalized deficit divided by $C$ equal to

$$
\frac{w\tau_i^2\int WPD}{w^2\int WD^2+(b^2-2)w\tau_i^2\int WPD+\tau_i^4\int WP^2}.
$$

The positive common moments and the leading term in $w$ force equal positive $\tau_i$ if these rational functions agree identically. Thus $L=6$ is insufficient as well.

## 2. Six incident modes suffice, even for the integrated complex response

At $L=7$ we may multiply the degree-four field factor $wD-\lambda\tau_i^2P$ in $u$ by a linear polynomial in $u$. Its two coefficients can depend on frequency, but must arise from one finite history. The following construction enforces that requirement.

Define $M_k=\int_0^1 W x^k PD\,dx$ for $k=0,1$ and let $\mathbb E_k$ denote expectation with that normalized weight. Define the two planar points for each hypothesis

$$
V_{ik}(w)=\left(
\mathbb E_k[\sqrt{z_i}-w/\sqrt{z_i}],\
\mathbb E_k[z_i+w^2/z_i]
\right).
$$

Write $A,B,C',D'$ for $V_{00},V_{01},V_{10},V_{11}$ and $[A,B,C']$ for $\det(B-A,C'-A)$. For the two segments to intersect, it suffices that the following four cubic polynomials be strictly positive at $w\ge0$:

$$
H_{00}=-[C',D',B],\qquad H_{01}=[C',D',A],\qquad
H_{10}=[A,B,D'],\qquad H_{11}=-[A,B,C'].
$$

These weights satisfy $\sum_k H_{0k}=\sum_k H_{1k}$ and $\sum_k H_{0k}V_{0k}=\sum_k H_{1k}V_{1k}$ by the determinant identity for a segment crossing. The exact check below proves all 16 coefficients positive, even before choosing a frequency. Multiplying all four weights by the same positive constant preserves both identities.

Each $H_{ik}(q^2)$ is a real polynomial of degree six strictly positive on the real axis. Split its roots into conjugate pairs. Take the three upper half-plane roots with multiplicities and the positive square root of the leading coefficient to form $h_{ik}(q)$ with $|h_{ik}(q)|^2=H_{ik}(q^2)$ on real $q$. Choose a common envelope transform $e(q)$. The required incident field is

$$
I_i=e(q)\,(1-x)\frac{wD-\lambda\tau_i^2P}{\tau_i}
\left(\frac{h_{i0}}{\sqrt{M_0}}+u\frac{h_{i1}}{\sqrt{M_1}}\right).
$$

This is a coherent sum. Its even-odd cross terms integrate out. With $V_{ik}=(X_{ik},Y_{ik})$, direct substitution gives

$$
\begin{aligned}
Z_i &= |e|^2 \sum_k H_{ik}\,[Y_{ik}+(b^2-2)w],\\
\|O_i\|^2 &= r_\infty^2 Z_i-C w |e|^2\sum_k H_{ik},\\
\langle I_i,O_i\rangle &= r_\infty Z_i+
J |e|^2\sum_k H_{ik}\,[-b w+\mathrm{i}q X_{ik}] .
\end{aligned}
$$

The segment identities make every right-hand side identical between the candidates. All equalities are simultaneous. No independent refit at each frequency has been assumed.

**Ordinary time histories.** For any $T>0$ set $\ell_t=T/6$ and use the sixfold convolution of $e^{-t}\mathbf 1_{[0,\ell_t]}$ as time envelope. Its Fourier transform is $e(q)=[(1-\exp((-1+\mathrm{i}q)\ell_t))/(1-\mathrm{i}q)]^6$, nonzero on the real axis. The source is this envelope acted on by the polynomial in $q$ above with $q$ replaced by $\mathrm{i}\partial_t$. The highest degree is five. Distributing at most five weak derivatives among distinct convolution factors leaves at least one integrable factor convolved with finite measures. The result is an ordinary integrable field supported in $[0,T]$. Pair the complex $m=2$ sector with its conjugate to obtain a real wave. There is no compact-support claim about the reflected tail.

The example prescribes incoming port data. If a regular static scalar limit requires zero input at $q=0$, multiply both histories in frequency by $q$ and use seven convolution factors of width $T/7$. All matching identities survive, with normalized readings taken away from zero.

For the original sixfold example, on any compact band the incident norm has a positive minimum. There is therefore some finite common budget relative to a floor. Short duration can entail very large derivatives. This existence argument makes no small-budget claim.

## 3. Exact checks and independent replay

[cutoff.py](cutoff.py) uses rational arithmetic. With $x=u^2$, the weights in each $M_k$ carry a common factor of two on $0\le u\le1$. The four moment numerators use respectively $D^2\sqrt P$, $P^2\sqrt P$, $P^2\sqrt D$, $PD\sqrt D$ multiplied by $(1-x)^2x^k$, with the appropriate powers of $\tau_i$. The denominator uses $PD\sqrt P$. Dropping constant square roots rescales the first coordinate by the same positive factor $\sqrt{P_0/D_0}$ for every point.

For $R=P$ or $D$, expand $\sqrt{R/R_0}=\sqrt{1+t}$ with $0\le t<0.16$. Coefficients of $t$ and the multiplying angular polynomials are nonnegative. The even partial sum through 24 is a lower bound and the next odd sum an upper bound by the alternating-series remainder. The integral of $u^{2n}(1-u^2)^2$ from zero to one is $8/[(2n+1)(2n+3)(2n+5)]$. Use it term by term. Enlarge the integral bounds outward to multiples of $10^{-25}$ before interval operations. Enclose $\ln4=4\operatorname{atanh}(1/3)$ by 24 positive terms and a geometric tail. The smallest lower bound among all cubic coefficients exceeds $3.19\times10^{-10}$ in the rescaled coordinates. The largest enclosure width is below $4.2\times10^{-26}$.

[coherent.py](coherent.py) constructs numerical spectral factors and evaluates the unprojected complex port law on both hemispheres using Gauss–Legendre quadrature. Numerical replay checks the algebra separately from the rational sign proof. [The tests](test_cutoff.py) also transform a finite time-domain pulse independently and check the necessity of the matching factors.

## 4. Exact uniqueness versus noise tolerance

For $4\le L\le6$, exact uniqueness on an open band does **not** give a uniform gap when there is no strength budget. On a compact positive band, start from the [smooth three-mode match](../boundary/PROOF.md#2-smooth-matching-on-the-entire-axis-with-three-modes). Approximate each continuous angular coefficient uniformly by polynomials in $q$. Each monomial is itself the uniform limit of $[(e^{iqh}-1)/(\mathrm{i}h)]^n$ with $nh<T$. Replace the resulting impulses by sufficiently narrow ordinary boxes inside the same window. Nonzero normalizations stay away from zero and the powers converge uniformly. The required amplitudes can grow without bound.

For fixed finite $B$ and $T$, with a common norm floor $m_0>0$ throughout a compact band with interior, the conclusion changes. The closure in vector measures with variation at most $B$ is weak-star compact. Their transforms are uniformly bounded and equicontinuous on the band, so subsequences converge uniformly. The floor is closed and normalized powers are continuous there. The lower-bound proof included measures, so the two nonempty compact images for $L\le6$ are disjoint. Their minimum sup-norm distance is positive. This argument gives no numerical lower bound for a particular instrument. It needs a floor across the band, stronger than the two sampled floors in [the finite-probe test](TWO_PROBES.md).

The results depend on the prescribed material, independent source fits and collection of every reflected direction. They do not show which incident histories can be generated by a physical merger, propagated through a Kerr exterior or measured in detector strain.
