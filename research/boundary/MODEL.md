# A rotating scalar boundary with energy storage

## Kinematics and sign

Use Boyer–Lindquist coordinates, signature $(-+++)$ and $G=c_{\mathrm{light}}=M=1$. Put a timelike surface at $r=R>1+\sqrt{1-a^2}$, with $|a|<1$, fixed angular velocity $\Omega$ and outward normal toward increasing $r$. Define

$$
v=\sin^2\theta,\quad B=R^2+a^2,\quad
\Sigma=B-a^2v,\quad \Delta_r=B-2R,\quad n=\sqrt{\Delta_r/\Sigma}\,\partial_r .
$$

The material moves along $\chi=\partial_t+\Omega\partial_\phi$. Its proper-time derivative is $D=\chi/N$, where contracting the Kerr metric gives

$$
N^2=-\chi^2=1-\Omega^2 Bv-\frac{2R(1-a\Omega v)^2}{B-a^2v}.
$$

Require $N^2>0$ everywhere. The example uses $a=0.7$, $R=2.4$ and the single rigid rate $\Omega=2aR/(B^2-a^2\Delta_r)$, equal to the zero-angular-momentum observer rate at the equator only. The squared linear numerator divided by the positive affine denominator is convex in $v$ (its second derivative is $2(a^2-a\Omega B)^2/\Sigma^3$). Thus $N^2$ is concave. Its initial slope is about $-0.013985$, so $N$ decreases from $0.481664$ at the pole to $0.466661$ at the equator. Both endpoints are timelike.

The induced worldtube volume per coordinate time is $\sqrt{\Delta_r\Sigma}\sin\theta\,d\theta\,d\phi=N\,dA_{\mathrm{rest}}$. This follows either from the determinant of the $(t,\theta,\phi)$ metric block or by projecting the angular area orthogonally to the material velocity. Rotation matters for the area convention.

## Postulated material law

Let $\Phi$ be a real minimally coupled scalar. Use a real local oscillator $X$ per unit proper area with no angular transport. Write $U=D\Phi$ for the proper-time derivative and $V=n\Phi$ for the normal derivative. Choose

$$
D^2X+\gamma DX+\omega_0^2X=\sqrt g\,U,\qquad
V=yU+\sqrt g\,DX,\qquad y,g\ge0,\quad\gamma,\omega_0>0 .
$$

Here $g$ is a coupling rate, unrelated to a state degeneracy. Both $g$ and $\gamma$ have units of inverse proper time. $y$ is dimensionless. Multiplying the first equation by $DX$ gives

$$
UV=D E_X+yU^2+\gamma(DX)^2,\qquad
E_X=\tfrac12[(DX)^2+\omega_0^2X^2].
$$

Instantaneous power can be negative as the oscillator returns stored energy. With zero initial energy the integrated proper work is nonnegative. For the scalar stress tensor the inward Killing flux densities are $T_{nt}$ and $-T_{n\phi}$ for energy and angular momentum. Orthogonality of $n$ to the tube removes the trace term. After integrating in azimuth, periodicity removes the $\Omega\partial_\phi$ derivative, giving the balance per unit coordinate time

$$
P_E-\Omega P_J=\int N^2 UV\,dA_{\mathrm{rest}}
=\frac{d}{dt}\int N E_X\,dA_{\mathrm{rest}}
+\int N^2[yU^2+\gamma(DX)^2]\,dA_{\mathrm{rest}}.
$$

These are surface exchanges with a prescribed rotating reservoir. The law leaves the reservoir's secular evolution, heat transport and gravitational backreaction unspecified.

## Harmonic response and passivity

For zero initial data the proper Laplace variable $p$ gives

$$
Y(p)=V/U=y+\frac{g p}{p^2+\gamma p+\omega_0^2}.
$$

The oscillator poles lie in the left half-plane. For $\Re p>0$, $p+\gamma+\omega_0^2/p$ has positive real part, hence $\Re Y\ge0$. The causal incoming and outgoing normal characteristic amplitudes are $I=(U+V)/2$ and $O=(U-V)/2$. Their squared difference for real fields equals $UV$. Thus the local port reflection $r=O/I=(1-Y)/(1+Y)$ is analytic for $\Re p>0$ with $1-|r|^2=4\Re Y/|1+Y|^2\ge0$ there and on the frequency axis.

For $\Re[A(\theta)e^{im\phi-i\omega t}]$ put $k=\omega-m\Omega$ and $p=-ik/N$. Direct time averaging gives

$$
(P_E,P_J,P_E-\Omega P_J)
=\tfrac12(\omega k,mk,k^2)\int\Re Y(-ik/N)|A|^2\,dA_{\mathrm{rest}}.
$$

At $k=0$ a steady harmonic has zero flux. The continued value of $r$ there is a limit. For $\omega>0$ and $k<0$, negative inward Killing energy is consistent with positive dissipation in the rotating frame. Infinity flux, exterior feedback and stability require a separate calculation. For instance, an abstract return channel of gain $G$ and delay $T>0$ coupled to constant $r$ has poles solving $1-Gr e^{-pT}=0$ with $\Re p=\log|Gr|/T$. Even $|r|<1$ cannot rule out instability for arbitrary return gain. This example makes no claim about the actual Kerr exterior.

## What is collected

Write $q=|k|$, $c=N\omega_0$, $d=\gamma/\omega_0$, $j=g/\omega_0$. For $q>0$, direct substitution gives

$$
|r|^2=B_0-A F_b(\log(q/c)),\qquad
F_b(x)=\frac{b^2}{b^2+4\sinh^2 x},
$$

$$
B_0=\left(\frac{1-y}{1+y}\right)^2,\quad
b=d+\frac{j}{1+y},\qquad
A=\frac{4j[d(1-y^2)-yj]}{(1+y)^4 b^2}.
$$

The example uses $(y,d,j)=(1/4,1/20,1/40)$, hence $b=0.07$ and $A=416/1225$. Use $u=\cos\theta$. For a fixed $m$, full reflected power normalized by incident power is

$$
P(q)=\int |r|^2\,d\mu_q,\qquad
d\mu_q=\frac{|I_q(u)|^2H(u)\,du}{\int_{-1}^1|I_q|^2H\,du},\qquad H=N\sqrt\Sigma.
$$

The weight follows from $N^2 dA_{\mathrm{rest}}$ with constant factors canceled. These are normal port variables. Oblique propagation and the exterior solution can constrain which port amplitudes are possible. No outgoing truncation is used. For any orthogonal output projection $\Pi$ in this flux norm, the apparent loss equals true loss **plus** $\|(1-\Pi)rI\|^2$ for unit input. Missing modes can mimic absorption.

At $0<y<1$ and $j=d(1-y^2)/y$ there is no power contrast. The reflection is $(1-y)/(1+y)$ times $(iZ-d/y)/(iZ+d/y)$ for $k>0$ and $Z=c/q-q/c$. Phase still varies, and a truncated angular projection can manufacture a spectral feature. The tests include this exact control.

## Two scale diagnostics

**Ideal moment recovery.** For fixed illumination $\mu$ and $A\ne0$ take $D_q=B_0-P(q)$. On one ray $F_b(\log(q/c))$ is invariant under $q\mapsto c^2/q$. Substitution shows that its integrals against $dq$ and $dq/q^2$ are proportional to $c$ and $1/c$ with the same finite factor. Consequently

$$
\frac{\int_0^\infty D_q\,dq}{\int_0^\infty D_q\,dq/q^2}
=\omega_0^2\frac{\langle N\rangle_\mu}{\langle 1/N\rangle_\mu}.
$$

This requires both tails and known angular weighting to infer the proper frequency. A finite-band truncation can give a biased answer. Even exact recovery leaves the $K$ degeneracy.

**A latitude alias.** For $s=K=1$, $\omega_0=\tau$. On the same surface, $v_0=0.4$ and $v_1\simeq0.538191318520$ give $N(v_0)\tau_0=N(v_1)\tau_1\simeq0.656708232642$. Existence follows by the intermediate value theorem. With fixed $d,j,y$ the local complex responses coincide for every signed $k$. For arbitrary illumination one can also choose any smooth log-center density supported strictly inside the common interval and pull it back along each monotone clock with its Jacobian. This matches integrated power, without singular rays. A finite spherical basis imposes a much stronger constraint, treated in [the proof](PROOF.md).
