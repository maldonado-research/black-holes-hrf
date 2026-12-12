# What changes when the angular pattern is allowed to vary?

Use the [surface model](MODEL.md) and the [two benchmark candidates](README.md). All powers here are exact, unresolved surface fractions. Assume the fixed example parameters unless specified. We allow a separate fitted illumination for each hypothesis. The proofs distinguish a frequency-independent normalized pattern from a pattern allowed to change smoothly with frequency.

## 1. Reduction to positive angular integrals

For ordinary scalar spherical harmonics with $m=2$ and $2\le\ell\le L$, the incident angular span after removing the common azimuthal factor is

$$
(1-u^2)\sum_{j=0}^{L-2}a_j u^j,\qquad -1\le u\le1.
$$

Indeed the second derivatives of the Legendre polynomials have successive degrees $0$ through $L-2$. These are input coordinates. No assumption of diagonal scattering in this basis is made. The multiplication by $r(u)$ can populate higher outgoing modes.

Set $z=(N\tau_i)^2$ and compactify the positive frequency axis by $p=q^2/(1+q^2)$. Here $p$ is a real coordinate, separate from the Laplace variable in the model note. Algebra gives

$$
G(p,z)=\frac{z}{[p-(1-p)z]^2+b^2p(1-p)z},\qquad
P_i=B_0-A b^2 p(1-p)\int G(p,z)\,d\mu.
$$

The denominator is strictly positive for $0\le p\le1$, $z>0$. For $j=0,1,2$ let $f_{ij}(p)$ be the average of $G$ with density proportional to $H(u)(1-u^2)^2u^{2j}$. These three particular averages use even weights, so integration over $[0,1]$ suffices. Cross terms for general fields must be included unless canceled explicitly.

## 2. Smooth matching on the entire axis with three modes

The [integer certificate](certify.py) proves both inequalities on the closed interval $[0,1]$,

$$
\max_j f_{0j}>\min_j f_{1j},\qquad
\max_j f_{1j}>\min_j f_{0j}.
$$

We give a single smooth construction, since independently fitting a grid of frequencies would be a weaker statement. At each $p$ choose weights

$$
w_{ij}(t,p)=\frac{\exp[(-1)^i t f_{ij}(p)]}{\sum_k\exp[(-1)^i t f_{ik}(p)]}.
$$

Set the difference of the two weighted means to zero. Its limits as $t$ tends to minus and plus infinity are strictly negative and positive respectively by the two inequalities. Its derivative is the sum of the two weighted variances. They cannot both vanish, since that would require both rows constant in $j$, contradicting the strict inequalities together. Hence a unique finite root exists. The averages are smooth by differentiation under the integral on a compact positive domain. The implicit function theorem gives a smooth root and smooth positive weights across the interval.

For each hypothesis, normalize the real patterns $(1-u^2)u^j$ individually in the $H$ norm, calling them $e_j$. Illuminate with

$$
I_i=\sqrt{w_{i0}}e_0+\sqrt{w_{i1}}e_1+\mathrm{i}\sqrt{w_{i2}}e_2 .
$$

The two even patterns are in phase quadrature. Odd-even cross terms integrate to zero on the full sphere for both incident and reflected power. This single coherent field has unit incident power and realizes the weighted average exactly. The two reflected powers therefore agree for **every** $q>0$. The construction also works in larger incident spaces containing these shapes. The minimum directed slack reported by the script concerns rescaled averages, not physical overlap width. Physical contrast vanishes in both tails.

[match.py](match.py) solves the scalar equation using a common affine rescaling for conditioning and checks the resulting fields directly against complex reflection. It constructs smooth spectral patterns. No causal source generating those patterns through a Kerr exterior is asserted.

## 3. Two conditional separation results

**Two modes at a single frequency.** At $L=3$ the two real basis shapes have opposite parity. Every complex combination has integrated power between the two pure powers. At $q=0.6526$ the upper bound on $\max(f_{00},f_{01})$ is below the lower bound on $\min(f_{10},f_{11})$. Multiplication by $A b^2 p(1-p)>0$ certifies a gap exceeding $0.0001$ in power, with the $\tau_0$ powers higher. This is a single selected frequency.

**Three modes at a pair of frequencies.** Require a common normalized incident angular profile within each hypothesis at $q_a=0.626$ and $q_b=0.662$. Overall phase and amplitude can change. Define

$$
S_i=0.57P_i(q_a)+0.43P_i(q_b).
$$

Let $s_i(u)$ be this score for one latitude, and let $D_0=0.15505-s_0(u)$, $D_1=s_1(u)-0.15525$. For either function form moments $J_j=\int_0^1 H(1-u^2)^2u^{2j}D_i\,du$. By parity the signed form on the full sphere is twice the matrix

$$
\begin{pmatrix}J_0&0&J_1\\0&J_1&0\\J_1&0&J_2\end{pmatrix}.
$$

The certificate bounds each $J_j$ strictly above zero and $J_0J_2>J_1^2$ for both hypotheses. Thus all nonzero complex profiles in this span satisfy $S_0<0.15505$ and $S_1>0.15525$. For orientation, the numerical eigenvalue ranges are approximately $[0.15403519,0.15497931]$ and $[0.15532747,0.15626078]$. The bounds use outward enclosures rather than rounded eigenvalues.

### How much change is allowed?

Let $\delta$ be total variation distance $\sup_E|\mu_a(E)-\mu_b(E)|$ between normalized incident power measures within one hypothesis. Assume the first pattern lies in the three-mode span. At $q_b$, all centers lie between $0.6441$ and $0.668$. The oscillation of local power is less than $0.130$, verified by bounding $(q_b/c-c/q_b)^2$ at the two endpoints and comparing against the resonant value. The second average changes by at most $0.130\delta$ relative to freezing the first measure. With absolute per-bin errors $\epsilon_a,\epsilon_b$, threshold $0.15515$ remains valid if

$$
0.0559\delta+0.57\epsilon_a+0.43\epsilon_b < 0.00010 .
$$

For instance $\delta\le0.0017$ leaves a conservative absolute score allowance of $0.00000497$. This is a sufficient deterministic condition. It supplies no measured bound on the illumination or readout. Errors in geometry, clocks, frequency or material require additional analysis.

## 4. A fourth mode defeats both selected powers

For $L=5$ define $v=1-u^2$. Use the odd profiles $v u(1-3u^2)$ under $\tau_0$ and $v u(1-u^2)$ under $\tau_1$, and use the even profile $v$ under both. Normalize each in the flux norm. The field $\sqrt{1-\alpha_i}\,I_{\mathrm{odd}}+\sqrt{\alpha_i}\,I_{\mathrm{even}}$ with fixed $\alpha_i\in[0,1]$ traces a straight segment in the plane $(P(q_a),P(q_b))$ by parity.

[pair.py](pair.py) encloses the four endpoints and proves a proper crossing. For each segment's supporting line, the endpoints of the other have strictly opposite orientations. Signed double triangle area is affine in each coordinate separately, so the extrema over independent endpoint boxes occur at vertices. The use of rescaled $G$ coordinates is valid because the affine map to powers is common to both hypotheses and invertible at the two probes. Numerical solutions give $\alpha_0\simeq0.189726$, $\alpha_1\simeq0.192141$ and shared powers near $(0.210819,0.081271)$. Matching this pair does not imply matching a third frequency.

## 5. Fixed finite patterns on an open band

Assume fixed nonzero finite angular polynomials for each candidate, the same known $K,s,N,d,j,y$, and $A\ne0$. No two different positive $\tau$ values can have identical full power on any open band. To see this, push the normalized illumination forward to a probability measure $\nu_i$ on $\log c$ in fixed frequency units. In log frequency the power deficit divided by $A$ is $F_b*\nu_i$.

The kernel extends analytically to a strip around the real axis since $b>0$ and its denominator has no zeros in a sufficiently narrow strip. The measures have compact support. Equality on an open band extends along the real line. The integrable kernel has positive integral, so its Fourier transform is nonzero near zero. The two measure transforms must agree there. They are entire by compact support, hence coincide everywhere. Uniqueness of Fourier transforms gives identical measures.

A nonzero finite polynomial illuminates every open latitude interval with positive mass. Thus each measure has full support from $\log(N_{\min}K\tau_i/s)$ to $\log(N_{\max}K\tau_i/s)$. These endpoints differ for distinct candidates, a contradiction. For any **fixed finite** mode cutoff and two fixed candidates the normalized coefficient spheres are compact. Continuity therefore gives positive minimum sup-norm separation on a compact band with nonempty interior. The proof gives no useful size for that margin and no bound uniform in mode cutoff. It does not extend to frequency-dependent profiles.

## 6. How the interval checks work

All decimals used in the certificates designate rational numbers except $\ln4$, enclosed by 20 positive terms of $4\operatorname{atanh}(1/3)$ and a geometric remainder bound. Geometry and angular polynomial integrals use rational arithmetic. The square root in $H$ is bounded by integer square root at scale $10^{16}$ with one unit added to the upper bound. Both $H$ and $N$ increase on $0\le u\le1$ by the [clock derivative](MODEL.md). Exact positive polynomial masses on each cell multiply these endpoint bounds.

For a frequency interval $[m/d,(m+1)/d]$, bound $p-(1-p)z$ at opposite corners. Its squared minimum is zero if the interval straddles zero. Bound the positive factors $p$, $1-p$ and $z$ separately in the second denominator term. Enclose the quotient by rounding down for the lower bound and up for the upper. Divide accumulated numerator bounds by the opposite bounds for the positive normalization. For the signed form, first enclose normalized signed moments, check positivity, then restore each normalization before taking the determinant bound.

* The full-axis proof uses 128 angular cells. It bisects any unresolved frequency interval until both directed comparisons hold, raising an error if depth 24 would be exceeded. The accepted leaves cover the root interval by construction.
* The two-mode witness uses 2,048 angular cells. The fixed three-mode score and four-mode intersection use 4,096. Finite probes use enclosing frequency intervals and exact rescaling at the specified probes where needed.
* [modes.py](modes.py) independently computes numerical extrema as eigenvalues of the form for $|r|^2$ in a flux-orthonormal input basis. Tests compare 96 and 192 Gauss–Legendre nodes. This calculation also produces the figure. Projection of the complex outgoing field onto the input span would answer a different question.

## 7. A separate bound when only the center range is known

At fixed $s$, allow positive $K$ and $N$ to range independently over closed intervals, and arbitrary rays including point masses. Let $W=\log(K_{\max}/K_{\min})+\log(N_{\max}/N_{\min})$ and $\Delta=\log(\tau_1/\tau_0)>0$. If $\Delta\le W$, the center intervals touch or overlap. Choose the same center and same normalized material under both hypotheses. The entire local response agrees. This is an existence claim. Restrictions on angular support or coupled $K,N$ can change the conclusion.

If $\Delta>W$, probe at offsets $\pm h$ from the midpoint between the two log-center interval midpoints, with $h>W/2$. For every ray the distance in log frequency from the probe on its own side is at most $u_* = |h-\Delta/2|+W/2$. The other probe is at least $v_* = h+(\Delta-W)/2 > u_*$ away. As $F_b$ decreases with absolute distance, a known common nonzero contrast sign gives opposite power orderings even for frequency-dependent weights. Assume uniform material within each hypothesis, $|A|\ge A_{\min}>0$ and $0<b_-\le b\le b_+$. The magnitude of either difference is at least

$$
A_{\min}\min_{b\in\{b_-,b_+\}}\frac{b^2(V-U)}{(b^2+U)(b^2+V)},\quad
U=4\sinh^2 u_*,\qquad V=4\sinh^2 v_* .
$$

The derivative in $b^2$ has the sign of $UV-b^4$, so the minimum lies at an endpoint. Errors smaller than half this bound in each normalized power preserve the ordering. [response.py](response.py) illustrates this with an artificial narrow span $W=0.002$. The full example Kerr span alone is about $0.03164$, larger than the historical log gap $0.00435544$. The narrow-span guarantee therefore cannot be applied to the unrestricted example.
