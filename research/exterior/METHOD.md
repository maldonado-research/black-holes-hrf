# From a rotating surface to a distant scalar field

## Conventions

Use the [surface model](../boundary/MODEL.md) in Boyer–Lindquist coordinates with $G=c_{\rm light}=M=1$, $a=0.7$, $R=2.4$, $m=2$, $u=\cos\theta$. Define

$$
B=r^2+a^2,\quad \Delta=B-2r,\quad \Sigma=r^2+a^2u^2,\quad
\Omega=\frac{2aR}{B_R^2-a^2\Delta_R},\qquad
q=\omega-m\Omega>0.
$$

The material lapse is $N=\sqrt{-g(\partial_t+\Omega\partial_\phi,\partial_t+\Omega\partial_\phi)}$ at $R$. The surface is timelike outside the would-be Kerr horizon. The background, material rotation and reservoir are prescribed. Write the field with factor $e^{im\phi-i\omega t}/\sqrt{2\pi}$ suppressed and use the usual complex representation of a real wave. Angular frequencies are in inverse mass units. These are scattering states at real frequencies.

The proper oscillator law gives $V=Y_i U_{\rm time}$ with normal derivative $V=\sqrt{\Delta_R/\Sigma_R}\,\partial_r\Phi$ toward larger $r$, $U_{\rm time}=-iq\Phi/N$ and

$$
Y_i=\frac14+\frac{1/40}{1/20+i(N\tau_i/q-q/(N\tau_i))}.
$$

Thus $\Delta_R\partial_r\Phi=-iq C Y_i\Phi$, $C=\sqrt{\Delta_R\Sigma_R}/N$. Changing clocks also changes the dimensional oscillator damping and coupling to hold their ratios fixed. Keeping those rates fixed would give a different experiment.

## Propagation through the exterior

Separate the **massless spin-zero** wave equation on Kerr. Take real regular spheroidal modes $S_\ell$ orthonormal in $du$. With $K_r=\omega B-am$ and $\lambda_\ell=A_\ell+(a\omega)^2-2am\omega$, the angular and radial equations are

$$
[(1-u^2)S_\ell']'+
[A_\ell+(a\omega u)^2-m^2/(1-u^2)]S_\ell=0,
$$

$$
(\Delta U_\ell')'+[K_r^2/\Delta-\lambda_\ell]U_\ell=0.
$$

The radial function $U_\ell$ is outgoing with $U_\ell\sim e^{i\omega r_*}/r$. The incoming solution is its complex conjugate. Fix the phase by

$$
r_\pm=1\pm\sqrt{1-a^2},\qquad
r_*=r+\frac{2r_+\log(r-r_+)-2r_-\log(r-r_-)}{r_+-r_-}.
$$

[kerr.py](kerr.py) diagonalizes the angular operator in normalized associated Legendre functions. Multiplication by $u$ couples degrees $\ell$ and $\ell+1$ with coefficient $\sqrt{((\ell+1)^2-m^2)/(4(\ell+1)^2-1)}$. We include the next degree before squaring this matrix and diagonalize each parity separately. The coefficient of the corresponding spherical degree is positive. See [external equation conventions](SOURCES.md).

To initialize the radial calculation, write $U=e^{i\omega r_*}G$ with $G=\sum_{n=1}^p c_{n-1}r^{-n}$ asymptotically, $c_0=1$. After multiplication by $\Delta$ the equation becomes

$$
\Delta^2 G''+\Delta(\Delta'+2i\omega B)G'
+[\Delta(2i\omega r-\lambda)-2am\omega B+a^2m^2]G=0.
$$

At power $r^{3-n}$ the coefficient of $c_{n-1}$ is $2i\omega(1-n)$, giving the recurrence from $n=2$ on. Restore the phase and integrate $(U,\Delta U')$ inwards with SciPy DOP853. At $R$ set $D=\operatorname{diag}(U_\ell)$ and $Z=\operatorname{diag}(\Delta_R U_\ell'/U_\ell)$. Large angular barriers make direct evaluation of the small imaginary part unreliable. We use the Wronskian $\Im Z_{\ell\ell}=\omega/|U_\ell|^2$ and retain the raw discrepancy as a diagnostic. This enforces flux in the algebra, so flux alone cannot verify the radial integration.

Project $C Y_i$ between the retained modes to obtain $M_i$ by Gauss–Legendre quadrature. The [matching and flux proof](BOUND.md) gives the surface coefficients and output at infinity for input $x$,

$$
F_i=(Z+iqM_i)^{-1}2i\omega D^{-1}x,\qquad
y_i=\mathcal S_i x=D^{-1}(F_i-\overline D x).
$$

This expression avoids subtracting large radial terms to construct the forcing. It includes angular coupling and repeated scattering between the surface and exterior. The finite matrix is invertible at the stated real frequencies. This gives no conclusion about growing modes, the superradiant sector, or the stability of a short-pulse evolution.

## Two different measurements

**Integrated power.** Use the previous [angular power masks](../causal/ANGULAR.md). Surface scores integrate the masked squared reflected characteristic $(U_{\rm time}-V)/2$ with weight $N\sqrt{\Sigma_R}$ and divide by the corresponding unmasked incoming power. At infinity use $\int W(u^2)|\sum S_\ell(u)y_{i\ell}|^2du/\|x\|^2$. The full return uses $W=1$. These denominators refer to different locations. Surface averages describe the local waves including feedback.

The first three numerical columns use unit incident **spheroidal** degree 2 at infinity. The last column allows every unit complex mixture of incoming spheroidal degrees 2 and 3 and keeps all computed outgoing degrees. Its endpoints are eigenvalues of the corresponding two-column weighted Gram matrix. The mask is even and the two inputs have opposite parity, so varying their incident powers continuously fills the interval.

| $q$ | Clock | Masked surface | Total far | Masked far | Range of masked far |
|---|---|---:|---:|---:|---:|
| 0.626 | 0 | 0.163550 | 0.038168 | 0.035074 | 0.035074 – 0.207379 |
| 0.626 | 1 | 0.183275 | 0.051731 | 0.047582 | 0.047582 – 0.213524 |
| 0.730 | 0 | 0.318953 | 0.274337 | 0.262384 | 0.256276 – 0.262384 |
| 0.730 | 1 | 0.317160 | 0.273520 | 0.261605 | 0.257817 – 0.261605 |

For example, at the first probe the incident degree-3 power fraction $(0.10-\mathrm{min})/(\mathrm{max}-\mathrm{min})$ matches 0.10 under either clock using the respective extrema. At the second probe 0.26 lies in both intervals. These results concern separate readings with refitted sources. They do not rule out other masks or tests.

**Complex field in one direction.** Use a fixed **spherical** illumination vector across frequencies. Let $P_{\ell j}=\int S_\ell(u)\widehat P_j^m(u)\,du$ for unit-normalized associated Legendre functions. For each detuning and model, the row in [transfer.csv](transfer.csv) equals

$$
(S_2(0.4),\ldots,S_L(0.4))\,\mathcal S_i\,P
$$

for $j=2,3,4$. The table stores these three complex entries separately with the azimuth factor suppressed. The angular projection is recomputed at every frequency. The receiver coherently sums outgoing modes. Using a sum of modal powers here would discard interference. A point reading has no universal unit operator norm over an unbounded mode space. Use the [arrival-time test](DELAY.md) for this observable.

## Reproducibility and numerical limits

[experiment.py](experiment.py) uses seven detunings, the six in the transfer table and 0.730. The stored table comes from the middle row, rounded to 12 decimal places. For each run the angular basis extends beyond the retained cutoff $L$. The Robin residual is the weighted Euclidean operator norm from incident coefficients to the sampled values of $\Delta_R\Phi'+iq C Y_i\Phi$. Its projection onto the retained modes is small by construction. The full sampled residual measures additional angular content that a projected check misses.

| $L$ | Extra degrees | Nodes | Start radius | Series terms | Relative tolerance | Max sampled residual |
|---|---:|---:|---:|---:|---:|---:|
| 14 | 10 | 96 | 140 | 20 | $2\times10^{-12}$ | $3.02\times10^{-4}$ |
| 22 | 16 | 192 | 220 | 28 | $6\times10^{-14}$ | $2.00\times10^{-6}$ |
| 30 | 20 | 256 | 260 | 32 | $5\times10^{-14}$ | $1.35\times10^{-8}$ |

The largest change of any complex table entry was below $2.4\times10^{-9}$ on the first refinement and $9\times10^{-14}$ on the second. The checks also compare the following implementations.

* [reference.py](reference.py) uses tridiagonal elimination for the angular eigenvalue and arbitrary-precision Taylor propagation after removing a phase with derivative $K_r/\Delta$. It gets both components of $Z$ from the derivative. At all seven probes and degrees 2 through 10, relative differences from the production radial solution were below $9\times10^{-13}$ for $U$ and $1.3\times10^{-13}$ for the restored $\Im Z$. The absolute errors in $A_\ell$ and $\Re Z$ were below $4\times10^{-14}$. These 63 comparisons cover the lower degrees.
* [crosscheck.py](crosscheck.py) solves an angular weak form in Jacobi polynomials, starts the radial solution with a different asymptotic expansion, and matches incoming and outgoing Robin data directly using column scaling and transpose symmetry. It shares the DOP853 integrator. All 36 complex entries agreed with the stored decimals within $1.1\times10^{-12}$ at both $L=22$ and $L=28$.

For a conditional error estimate with exact radial data, extend a truncated boundary solution to a larger common space by zero padding, with the same incident coefficients. If $r$ is its residual there, the trace error $e$ solves $(Z+iqM_i)e=\pm r$. Taking imaginary parts yields

$$
\omega\|D^{-1}e\|^2+\kappa\|e\|^2\le\|r\|\|e\|,\qquad
\kappa=q\min_u C(u)/4>0.
$$

Thus the **far coefficient** error is at most $\|r\|/(2\sqrt{\omega\kappa})$. The sampled residuals cannot certify an upper bound on all missing modes. A pointwise bound would also require control of angular evaluation and of the incident projection tail. We do not infer an infinite-resolution error bar from this estimate.
