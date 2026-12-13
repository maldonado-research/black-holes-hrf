# A quantitative separation test for the two probes

**13 December 2026 · Synthetic rotating scalar surface**

For the [specified material and geometry](../boundary/MODEL.md), restrict illumination to the scalar $m=2$ modes through $\ell=4$. At $T=1$ assume the source [budget and probe floor](BUDGET.md) satisfy $B/m_0\le 1.098$. Then the score

$$
S_i=0.567819 P_i(0.626)+0.432181 P_i(0.662)
$$

obeys **$S_0<0.1548518$ and $S_1>0.1548522$** for every admitted complex illumination. A threshold of 0.154852 therefore allows absolute weighted readout error below 0.0000002. This small allowance concerns only the fixed synthetic problem. Even the previous score with weights 0.57 and 0.43 would require its own check here.

At $B/m_0=1.102$ two [explicit causal sources](TWO_PROBES.md) can reproduce the same pair of powers. Thus the infimum budget ratio permitting that two-probe ambiguity lies between 1.098 and 1.102. This bracket allows a different source for each candidate and keeps all other model parameters fixed. The probes and score were selected by synthetic exploration. The efficiency of this score relative to all possible tests remains open.

## Turning a time constraint into a matrix inequality

Let $x,y$ be the angular fields at the probes normalized in the $H$ norm. Choose their phases to make $r=\langle x,y\rangle$ real and nonnegative, which leaves the powers unchanged. By the [source bound](BUDGET.md#consequence-for-the-three-mode-score) at the largest allowed ratio,

$$
1-r\le\frac{1.098^2\sin^2 d-2(1-\cos d)}{2\cos d},\qquad d=(0.662-0.626)/2=0.018.
$$

Here $1.098^2>2/(1+\cos^2 d)$, so the short-window branch applies. The script takes an upper bound $D$ by replacing $\sin d$ with $d-d^3/6+d^5/120$, $2(1-\cos d)$ with $d^2-d^4/12$ and the denominator with $2-d^2$. The numerator is positive.

Write $A_i,C_i$ for the two total reflected power forms, given by multiplication by the respective local powers and integration in the $H$ norm. Put $w=0.567819$. To verify each signed claim use the following constants.

| $i$ | $\sigma$ | $L$ | $\lambda$ | $\nu$ |
|---|---:|---:|---:|---:|
| 0 | +1 | 0.1548518 | 3.607 | −0.04288 |
| 1 | −1 | 0.1548522 | 3.193 | +0.04288 |

Let $U=(\sigma L-\lambda D)/2$. We check strict positivity of this quadratic form on all nonzero vector pairs in the three-mode space,

$$
(U-\nu)\|x\|^2+(U+\nu)\|y\|^2+
\tfrac{\lambda}{2}\|x-y\|^2-
\sigma\left[w A_i(x)+(1-w)C_i(y)\right].
$$

For unit vectors the two $\nu$ terms cancel and $\|x-y\|^2=2(1-r)\le 2D$. Positivity therefore implies $\sigma S_i<\sigma L$. Numerically searching over the largest eigenvalues suggested the constants in the table. The proof uses only the displayed values and the rational positivity check.

## Angular integration

Set $u=\cos\theta$, $v=1-u^2$, $H=N\sqrt{\Sigma}$, and expand each field in $v(1,u,u^2)$. For each entry only the moments of $H$ or $H P$ against $v^2 u^{2j}$ for $j=0,1,2$ are needed, where $P$ denotes the local power. Odd powers of $u$ integrate to zero. Drop the common factor of two and integrate over $[0,1]$.

[gate.py](gate.py) uses $n=4096$ equal cells. Interpolate the scalar functions $H$ and $H P$ linearly and integrate against the polynomials exactly. In cell $i$ the left and right basis functions are $i+1-nu$ and $nu-i$ respectively, where $nu$ means $n$ times $u$. Integrating their products with $1,u^2,\ldots,u^8$ gives integers after multiplying by $2520 n^9$. At every node the [clock calculation](../boundary/certify.py) encloses $H$ and $z=(N\tau_i)^2$ with rational endpoints. The power formula is

$$
P=\frac{9}{25}-\frac{416 q^2 z}{25[10000(q^2-z)^2+49 q^2z]} .
$$

The script bounds the square and positive terms separately and checks nodal error at most $10^{-12}$. To justify the interpolation error we give conservative derivative bounds for this example.

1. With the [geometry](../boundary/MODEL.md) let $b_r=r^2+a^2$ and $F=H^2=\Delta(1-a\Omega v)^2-v(a-b_r\Omega)^2$. Over $0\le u\le1$, $1.1<H<1.21$. Differentiating the quartic gives $|F'|\le 2[2\Delta a\Omega+(a-b_r\Omega)^2]<0.403$ and $|F''|\le0.403+8\Delta a^2\Omega^2<0.447$. Hence $|H'|<0.19$, $|H''|<0.25$.
2. For $l=\log N=(\log F-\log\Sigma)/2$, both $F'$ and $\Sigma'$ are nonnegative. Thus $|l'|\le\max(0.403/1.21,0.98/5.76)/2<0.17$. The bound on $|l''|$ is half the sum of $0.447/1.21$, $(0.403/1.21)^2$, $0.98/5.76$ and $(0.98/5.76)^2$, less than 0.35.
3. In $s=\log(q/(N\tau_i))$ the profile is $P=9/25-(416/1225)b^2/g(s)$ with $g=b^2+4\sinh^2 s$ and $b=0.07$. Maximizing $|g'/g|$ in $\cosh(2s)$ gives $4/(b\sqrt{4-b^2})<29$. Also $g''/g\le 8/b^2$. Since $b^2/g\le1$, its first two derivatives in $s$ are bounded in magnitude by 29 and $2\cdot29^2+8/b^2<3320$. The chain rule yields $|P'|<1.68$ and $|P''|<37$ in $u$, so $|(H P)''|<50$.

The interpolation error of a twice differentiable function on each cell is bounded by the maximum absolute second derivative divided by $8n^2$. Together with the nodal bounds this yields uniform errors $e_H=10^{-12}+1/(32n^2)$ and $e_P=10^{-12}+50/(8n^2)$.

The matrix check subtracts

$$
[(|U|+|\nu|+\lambda)e_H+\max(w,1-w)e_P]
\int_0^1 (|x|^2+|y|^2)_{\mathrm{even}}\,du
$$

from the interpolated form. Here the even part takes the average at $u$ and $-u$. This covers every entry simultaneously by $|x-y|^2\le 2(|x|^2+|y|^2)$. Exact positive pivots in successive Schur complements prove positivity for complex vectors as well as real vectors. No grid of trial illuminations is involved.

## Replay

~~~bash
python3 research/causal/gate.py
.venv/bin/python -B -m unittest research.causal.test_gate -v
~~~

The certificate uses standard-library integers and fractions. The [tests](test_gate.py) also compare an independent angular quadrature, check the interpolation weights on linear functions and confirm that overly coarse cells return an unresolved result.
