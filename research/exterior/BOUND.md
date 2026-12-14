# How much can the two clocks change a scattered wave?

**14 December 2026 · Synthetic scalar waves · Positive co-rotating frequency**

Send the **same** wave toward the same rotating surface in both models with unit incoming power at infinity. For the [specified material](../boundary/MODEL.md) and two clock values, the distance between the outgoing amplitude vectors is less than **0.057878**. The absolute difference in normalized power received through any fixed linear map of norm at most one is less than **0.044542**. This includes total outgoing power. The bounds apply at every $k=\omega-m\Omega=q>0$ with $\omega>0$ and any common finite spheroidal cutoff.

These upper limits supply no lower separation or detection threshold. The argument uses exact radial traces and angular integrals in the finite model. Passing to an infinite expansion would require justified convergence. The proof does not certify the numerical ODE solver.

## 1. Flux limits the effect of changing the surface

Use the [boundary conventions](../boundary/MODEL.md) with $R=2.4$, $a=0.7$, $M=1$, and $u=\cos\theta$. Suppress the factor $e^{im\phi-i\omega t}/\sqrt{2\pi}$. At fixed $(m,\omega)$ the real spheroidal functions $S_\ell(u)$ with angular eigenvalues $A_\ell$ are orthonormal in $du$. Write $U_\ell(r)$ for the outgoing radial solution normalized to $e^{i\omega r_*}/r$ asymptotically. Let

$$
D=\operatorname{diag} U_\ell(R),\qquad
Z=\operatorname{diag}\!\left[\Delta_R U_\ell'(R)/U_\ell(R)\right].
$$

The conserved radial Wronskian $\Delta\,\Im(\overline{U_\ell}U'_\ell)=\omega$ implies that $D$ is invertible and $\Im Z=\omega (D^\dagger D)^{-1}$. Use Euclidean norms of the far coefficients. The common time-averaged energy flux factor $\omega^2/2$ cancels in normalization by the incident power. The surface admittance $Y_i$ for clock $i$ gives the projected Robin matrix

$$
C=\sqrt{\Delta_R\Sigma}/N,\qquad
(M_i)_{\ell j}=\int_{-1}^1 S_\ell C Y_i S_j\,du.
$$

In particular $M_i^T=M_i$. The Hermitian real part $\Re_H M_i=(M_i+M_i^\dagger)/2$ is positive for $\Re Y_i>0$. With $x,y_i$ the incoming and outgoing far coefficients, the surface field has coefficients $F_i(x)=\overline D x+D y_i$. Its radial flux derivative has coefficients $ZF_i-2i\omega D^{-1}x$ by the Wronskian. Equating them to $-ikM_i F_i$ gives

$$
B_i=Z+ikM_i,\quad
F_i(x)=2i\omega B_i^{-1}D^{-1}x,\quad
y_i=\mathcal S_i x,\quad
\mathcal S_i=2i\omega D^{-1} B_i^{-1} D^{-1}-D^{-1}\overline D .
$$

The Hermitian imaginary part $(B_i-B_i^\dagger)/(2i)=\Im Z+k\Re_H M_i$ is positive definite. This proves finite invertibility at the stated real frequency. The transpose symmetry $\mathcal S_i^T=\mathcal S_i$ follows algebraically. Taking the imaginary part of the surface field paired with the radial flux derivative gives

$$
\omega(\|x\|^2-\|\mathcal S_i x\|^2)=k F_i(x)^\dagger \Re_H M_i F_i(x).
$$

Define $\eta=\sup_u |Y_1-Y_0|/\sqrt{\Re Y_1\Re Y_0}$. For any receiving vector $z$, subtraction of the two inverse matrices gives the exact identity

$$
z^\dagger(\mathcal S_1-\mathcal S_0)x
=-\frac{k}{2\omega}F_1(\overline z)^T(M_1-M_0)F_0(x).
$$

Apply Cauchy–Schwarz in $C\,du$ to this integral, then use the flux equation for $x$ and $\overline z$. Symmetry gives $\|\mathcal S_1\overline z\|=\|\mathcal S_1^\dagger z\|$. Thus

$$
|z^\dagger(\mathcal S_1-\mathcal S_0)x|
\le \frac{\eta}{2}
\sqrt{\|x\|^2-\|\mathcal S_0 x\|^2}
\sqrt{\|z\|^2-\|\mathcal S_1^\dagger z\|^2}.
\tag{1}
$$

Small absorption in either channel restricts sensitivity. The clocks can also be interchanged.

## 2. A uniform bound for the material

Fix $K=s=1$, $\tau_0=1.3802695723157803$, $\tau_1=\ln4$. At each latitude write $c_i=N\tau_i$, $h_i=c_i/q-q/c_i$. For the specified dimensionless damping and coupling,

$$
Y_i=\frac14+\frac{1/40}{1/20+i h_i},\qquad
\frac{|Y_1-Y_0|}{\sqrt{\Re Y_1\Re Y_0}}
=\frac{0.1|h_1-h_0|}{\sqrt{(b+h_0^2)(b+h_1^2)}},\qquad b=3/400 .
$$

Here $b$ denotes an algebraic constant distinct from the line width in the boundary note. Put $t=\sinh(\frac12\ln(\tau_1/\tau_0))$ and $w=\sinh^2(\ln(\sqrt{c_0c_1}/q))$. Then $(h_1-h_0)^2=16t^2(1+w)$, and the squared denominator is

$$
(b-4t^2+4w)^2+b(h_1-h_0)^2 .
$$

Because $0<b-4t^2<8$, the ratio $(b-4t^2+4w)^2/(1+w)$ strictly increases with $w\ge0$. The local maximum occurs at $q=\sqrt{c_0c_1}$. Consequently

$$
\eta\le\frac{0.4t}{b+4t^2}<0.1158521 .
$$

The [rational certificate](bound.py) uses $t^2=(\tau_1-\tau_0)^2/(4\tau_1\tau_0)$ and the [bounded series for $\ln4$](../boundary/certify.py). The squared upper envelope increases with $t^2$ while $4t^2<b$.

## 3. Amplitude and power envelopes

For unit $x,z$, denote the left side of (1) by $d$. Set $u_0=\|\mathcal S_0 x\|$, $u_1=\|\mathcal S_1^\dagger z\|$. Then $d\le u_0+u_1$. The geometric mean in (1) is at most $1-(u_0^2+u_1^2)/2\le1-d^2/4$. Solving the quadratic gives

$$
\|\mathcal S_1-\mathcal S_0\|\le\frac{2\eta}{\sqrt{4+\eta^2}+2}<0.057878 .
$$

For a common receiver $L$ with $\|L\|\le1$ and unit input $x$, order the clocks so $p=\|L\mathcal S_0 x\|\le r=\|L\mathcal S_1 x\|$. If $r>0$, take $z=L^\dagger L\mathcal S_1 x/r$. Then $\|z\|\le1$, $\|\mathcal S_1^\dagger z\|\ge r$, and the left side of (1) is at least $r-p$. Hence

$$
r-p\le\frac{\eta}{2}\sqrt{(1-p^2)(1-r^2)} .
\tag{2}
$$

If $r=0$ or $r=1$, equality of the two powers follows. Otherwise (2) is equivalent to $\operatorname{atanh} r-\operatorname{atanh} p\le H=\operatorname{asinh}(\eta/2)$. At positive $\eta$ the largest allowed difference $r^2-p^2$ uses $r=\tanh(\operatorname{atanh} p+H)$. Differentiation with respect to $\operatorname{atanh} p$ gives $2(r-p)(1-p^2-pr-r^2)$. The last factor decreases through zero exactly once. With $v=(r-p)/2$ and $j=(r+p)/2$, the maximizer therefore satisfies $3j^2+v^2=1$ and $\delta=\tanh H=3v/(1+2v^2)$. It follows that

$$
\delta=\frac{\eta}{\sqrt{4+\eta^2}},\qquad
v=\frac{2\delta}{3+\sqrt{9-8\delta^2}},\qquad
r^2-p^2\le4v\sqrt{(1-v^2)/3}<0.044542 .
$$

This is the optimum of the scalar constraint (2). There is no assertion that a particular Kerr exterior attains it. The rational checks use $v<0.0192908$ and monotonicity on $[0,1/2]$.

A calibrated mode projection or a normalized finite aperture can be a contraction. An arbitrary point value on the sky has no such normalization in the full angular space. Changing illumination, varying the material, allowing a free clock scale, or entering $k\le0$ changes the problem. Neither time-domain stability nor a statement about gravitational radiation follows.

## Reproduce from the repository root

~~~bash
python3 -B research/exterior/bound.py
.venv/bin/python -B -m unittest research.exterior.test_bound -v
~~~

The first command needs only the standard library. The NumPy tests include a synthetic coupled matrix with the required Wronskian and a separate check of the power extremum.
