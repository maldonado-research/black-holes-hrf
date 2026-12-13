# Two ordinary pulses can match both selected powers

**13 December 2026 · Synthetic scalar control**

In the [rotating surface example](../boundary/README.md), a single angular pattern held fixed at both probes distinguishes the two candidate clocks through angular degree four. Can a causal source of finite duration change the pattern enough to erase that distinction?

**Yes, in this example.** Each clock admits a different source on $0\le t\le 1$ with the same amplitude and budget constraints. Both sources give exactly the following pair of observables.

| Angular detuning $q$ | Incident norm | Total reflected fraction |
|---|---:|---:|
| 0.626 | 1 | 0.2100 |
| 0.662 | 1 | 0.0824 |

Each source has $\int_0^1\Vert f(t)\Vert_H\,dt<1.102$. The cost is an integrated amplitude in the surface flux norm. The incident norm floor applies at these two frequencies. We allow complex incident fields in the $m=2$ sector, with the conjugate sector supplied for a real wave. We use the same dimensionless units, prescribed surface and material as the [boundary model](../boundary/MODEL.md).

## 1. Choose the angles before constructing the pulses

Let $u=\cos\theta$, $v=1-u^2$ and $H=N\sqrt{\Sigma}$. Normalize each real profile $v(1+k u^2)$ in the norm given by integrating squared magnitude against $H\,du$ over $[-1,1]$. Only the even $\ell=2,4$ scalar harmonics are needed. Write $P_i(q,u)$ for the local reflected fraction at candidate $i$. For target $p_*$ define

$$
J_j=\int_0^1 H v^2 u^{2j} [P_i(q,u)-p_*]\,du .
$$

A profile has the required power exactly when $J_0+2kJ_1+k^2J_2=0$. The factor of two from the other hemisphere cancels. For each cell in the table below, the polynomial changes sign strictly across the indicated interval.

| Clock | $k_a$ at 0.626 | $k_b$ at 0.662 |
|---|---:|---:|
| $\tau_0=1.3802695723157803$ | [7.2418, 7.2423] | [6.9671, 6.9675] |
| $\tau_1=\ln 4$ | [1.4449, 1.4451] | [1.5213, 1.5214] |

The exact roots define unit vectors $X,Y$ at the two probes, respectively. They are nearly parallel. Define $I_j=\int_0^1 H v^2 u^{2j}\,du$ and $D(k)=I_0+2kI_1+k^2I_2$. The Gram determinant of the two unnormalized profiles gives their angle $\beta$ through

$$
\sin^2\beta=\frac{(k_a-k_b)^2(I_0I_2-I_1^2)}{D(k_a)D(k_b)} < 0.00831^2.
$$

The inner product is positive since both shapes are positive away from the poles. The targets were selected by numerical exploration of small angular changes. No minimum over all shapes or targets is claimed.

## 2. Construct one time history for each clock

Use $a(q)=\int f(t)e^{iqt}\,dt$, $q_c=(q_a+q_b)/2=0.644$, $\Delta=q_b-q_a=0.036$, box width $w=0.001$, $h=\Delta(1-w)/4$ and $z=\Delta w/4$. Define $\operatorname{sinc}(z)=\sin(z)/z$ and set

$$
C_\pm=\frac{1}{2\operatorname{sinc}(z)}
\left(\frac{X+Y}{2\cos h}\ \pm\ \frac{Y-X}{2\mathrm{i}\sin h}\right).
$$

For each hypothesis use the single source

$$
f(t)=\frac{e^{-\mathrm{i}q_c(t-1/2)}}{w}
\left[C_-\mathbf{1}_{[0,w]}(t)+C_+\mathbf{1}_{[1-w,1]}(t)\right].
$$

Integrating the two boxes gives $a(q_a)=e^{\mathrm{i}q_a/2}X$ and $a(q_b)=e^{\mathrm{i}q_b/2}Y$. This interpolation includes the finite pulse widths. There are no delta functions. The two edges of each pulse switch abruptly, and no bandwidth, peak amplitude or source energy cap was assumed.

The real and imaginary parts of each coefficient add in squared norm. The total cost $B=\Vert C_-\Vert_H+\Vert C_+\Vert_H$ satisfies

$$
B^2=\frac{\cos^2(\beta/2)/\cos^2 h + \sin^2(\beta/2)/\sin^2 h}{\operatorname{sinc}^2 z}.
$$

The certificate bounds $\sin^2(\beta/2)\le d^2/[2(2-d^2)]$ with $d=0.00831$ using $\cos\beta\ge1-d^2$. It rounds the other numerator factor up to one and uses the lower bounds $1-h^2/2$, $h-h^3/6$ and $1-z^2/6$ for $\cos h$, $\sin h$ and $\operatorname{sinc} z$. This proves the budget with room to spare.

## 3. Reproduce and interpret

From the repository root with the [existing Python environment](../boundary/README.md#reproduce), run

~~~bash
.venv/bin/python -B research/causal/two_probe.py
.venv/bin/python -B -m unittest research.causal.test_two_probe -v
~~~

The [certificate](two_probe.py) uses 4,096 angular cells and the [weighted linear interpolation bounds](GATE.md#angular-integration). It encloses each unnormalized signed moment and checks the polynomial at both endpoints. It bounds the angular difference using the largest possible root difference and the lower bounds on $D$. The pulse cost bound uses rational arithmetic throughout.

A separate floating point replay solves the quadratics, constructs the complex pulses and applies the local complex reflection law before integrating power. It gives costs near 1.101262 and 1.100732. The [tests](test_two_probe.py) also compare direct time integration with the box transform and check that coarse angle enclosures fail closed.

The example defeats this particular pair of unresolved power measurements under the stated allowances. The incoming waveforms can differ between the hypotheses. Measuring other frequencies, phase or angular channels, or constraining how the source excites the surface could change the result. No mapping to gravitational radiation, observed event or physical clock is established.
