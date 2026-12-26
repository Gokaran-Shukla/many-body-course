---
title: "Kubo Formulas, Conductivity and Vertex Corrections"
part: Part V · Response and Non-Equilibrium
focus: ★★★ Core
time: 8 h
summary: From self-energies to what is measured in transport and optics. Linear response; the current bubble and Drude's formula from Σ; optical conductivity and sum rule; ladders and the transport time; when vertex corrections vanish and when they are everything; diffusion and weak localisation; the anomalous and spin Hall effects - intrinsic, side jump, skew; and torques. Project - the spin Hall effect of a Rashba gas, with and without vertex.
tag: A lifetime is not yet a resistance. The ladder that belongs to Σ makes the difference.
first: 1,2,3,5
---

$G$ gives spectra. Conductivity, magnetic response and torque need a two-particle function. The simplest approximation is a bubble of two dressed $G$. Sometimes it's good, sometimes completely wrong, and the Ward identity of module 15 tells what must be added.

:::start
plain: A crowd leaving a stadium is slowed by collisions. But bumping into someone and going on in the same direction hardly delays you. Only collisions that turn you around count. The self-energy counts all bumps. The vertex correction tells which matter.
can: derive a conductivity from a self-energy
can: decide when vertex corrections are needed
can: compute intrinsic Hall conductivities
words: Kubo formula, Drude formula, vertex correction, transport time, optical sum rule, weak localisation, Berry curvature, spin Hall effect, side jump, skew scattering
:::

## 25.1 Linear response

A weak perturbation $-\hat B\,h(t)$ changes $\langle\hat A\rangle$ by $\int\chi_{AB}(t-t')h(t')\dd t'$ with

$$\chi_{AB}(t)=\frac{\ii}{\hbar}\theta(t)\langle[A(t),B(0)]\rangle,\qquad\sigma_{ab}(\omega)=\frac{1}{\ii\omega}\left[\Pi_{ab}(\omega)-\Pi_{ab}(0)\right],$$

$\Pi$ the retarded current–current function. Its imaginary part is dissipation, its thermal noise is related by the fluctuation–dissipation theorem.

:::feyn The bubble, and the ladder of impurity lines that dresses the vertex
w 0 1 0.8 1
g 0.8 1 3.2 1 0.6
g 3.2 1 0.8 1 0.6
w 3.2 1 4 1
t 4.7 1 +
w 5.4 1 6.2 1
g 6.2 1 8.6 1 0.6
g 8.6 1 6.2 1 0.6
d 7.4 0.25 7.4 1.75
w 8.6 1 9.4 1
t 10 1 + …
:::

## 25.2 The bubble

For a band with velocity $v_{\mathbf k}$ and spectral function $A(\mathbf k,\omega)$

$$\sigma(\nu)=\frac{2\pi e^2}{\hbar V}\sum_{\mathbf k}v_{\mathbf k}^2\int\dd\omega\,\frac{f(\omega)-f(\omega+\nu)}{\nu}A(\mathbf k,\omega)A(\mathbf k,\omega+\nu).$$

With $\Im\Sigma=-\frac{\hbar}{2\tau}$ constant this is **Drude's** law: $\sigma=\frac{ne^2\tau}{m}\frac1{1-\ii\nu\tau}$. Total weight is fixed, $\int_0^\infty\Re\sigma\,\dd\nu=\frac{\pi ne^2}{2m}$ (**f-sum rule**). Interaction that reduces $Z$ moves weight from the Drude peak to mid-infrared.

:::widget drude
:::

:::exercise Drude from Σ
In two dimensions with $\epsilon=k^2/2$ ($\hbar=m=e=1$), $\mu=1$. With $v_x^2\to\epsilon$ on average and the density of states $\frac1{\pi}$ (both spins) the zero-temperature bubble becomes $\sigma=\int_0^\infty\epsilon\,A(\epsilon)^2\,\dd\epsilon$ with $A=\frac{\gamma/\pi}{(\mu-\epsilon)^2+\gamma^2}$ (up to the constants collected in `sigma_dc`). Write `sigma_dc(gamma)`. Compare with $n\tau$, $n=\frac{\mu}{\pi}$, $\tau=\frac{1}{2\gamma}$.

```python starter
import numpy as np

def sigma_dc(gamma, mu=1.0):
    e = np.linspace(0, 200 * mu, 2000001)
    A = gamma / np.pi / ((mu - e) ** 2 + gamma**2)
    return np.sum(e * A) * (e[1] - e[0])
```

```python solution
import numpy as np

def sigma_dc(gamma, mu=1.0):
    e = np.linspace(0, 200 * mu, 2000001)
    A = gamma / np.pi / ((mu - e) ** 2 + gamma**2)
    return np.sum(e * A**2) * (e[1] - e[0])                # pi e^2 * (1/pi) * int e A^2
```

```python tests
import numpy as np
for g in (0.01, 0.03):
    check_close(sigma_dc(g) / (1 / np.pi / (2 * g)), 1.0, f"gamma = {g}: n tau", tol=0.01)
```

**Line by line.**

- $\int A^2\dd\epsilon=\frac{1}{2\pi\gamma}$: the product of *two* spectral functions gives $\tau$. One gives only the density of states.
- For $\gamma$ comparable to $\mu$ there are corrections of order $\gamma/\mu$, the regime where crossed diagrams enter as well.
:::

## 25.3 Ladders

The matching vertex for Born scattering is the ladder. For a spherical Fermi surface it's a geometric series and changes only one number:

$$\tau\to\tau_{tr},\qquad\frac1{\tau_{tr}}=2\pi n_i\rho\left\langle|u|^2(1-\cos\theta)\right\rangle .$$

Vertex corrections to the *current* **vanish** if scattering is isotropic ($\langle v\cos\theta\rangle=0$ average) — so also in DMFT, where $\Sigma$ and vertex are local. They **matter** for smooth disorder, for phonons at low $T$ ($T^5$ instead of $T^3$), and with spin–orbit coupling, where velocity contains spin.

They're *everything* for quantities protected by conservation: without impurities a Galilean-invariant electron gas has infinite conductivity although electrons collide. The bubble alone would give a finite one.

:::quiz single
A calculation of phonon-limited resistivity uses $\tau=\hbar/2|\Im\Sigma|$ ("relaxation-time approximation with the self-energy time"). At low temperature the result for a clean metal is
- [ ] exact
- [ ] negative
- [x] too large, by a factor that grows on cooling
- [ ] too small
> Small-angle phonons limit the lifetime but hardly the current. The correct weight $1-\cos\theta\sim(T/\Theta)^2$ lowers the resistivity. Solving the full Boltzmann equation is the same as summing the ladder.
:::

:::quiz single
For isotropic impurity scattering the transport time equals the lifetime. For a smooth potential from distant donors it is
- [ ] shorter
- [ ] equal
- [x] much longer
- [ ] zero
> Small deflections end the life of a momentum state but hardly slow the current. High-mobility transistors use this.
:::

## 25.4 Diffusion and weak localisation

The impurity ladder in the *density* channel has the pole $\frac{1}{-\ii\omega+Dq^2}$: diffusion. Maximally crossed diagrams give the same pole for $\mathbf q=\mathbf k+\mathbf k'$, and enhance *back*scattering:

$$\delta\sigma=-\frac{e^2}{\pi h}\ln\frac{\tau_\varphi}{\tau}\quad(2D).$$

A magnetic field destroys it: negative magnetoresistance, used to measure the phase coherence time $\tau_\varphi$. With strong spin–orbit coupling the sign reverses (weak antilocalisation).

## 25.5 Hall effects without a field

For several bands Kubo's formula has an interband part that survives without disorder:

$$\sigma_{xy}^{\rm int}=-\frac{e^2}\hbar\sum_n\int\frac{\dd^dk}{(2\pi)^d}f_n\,\Omega_n^z,\qquad\Omega^z_n=-2\Im\sum_{m\ne n}\frac{\bra nv_x\ket m\bra mv_y\ket n}{(\epsilon_n-\epsilon_m)^2}.$$

The **Berry curvature** (sign conventions vary). Replace $v_x$ by a spin or orbital current operator and get the intrinsic **spin and orbital Hall** conductivity; by a torque operator, the field-like and damping-like spin–orbit torque.

Disorder adds **side jump** (independent of $n_i$, from ladder diagrams) and **skew scattering** ($\propto1/n_i$, from three hits on one impurity). Side jump is as large as the intrinsic part and doesn't go away in the clean limit.

:::exercise Berry curvature of a massive Dirac cone
$H=k_x\sigma_x+k_y\sigma_y+m\sigma_z$. Write `sigma_xy(m, mu)` in units $e^2/h$ from the sum over bands, $\sigma_{xy}=-\frac{1}{2\pi}\int\dd^2k\sum_nf_n\Omega_n$ at $T=0$, using numerical eigenvectors along $k_x$ (rotation symmetry) or the formula.

```python starter
import numpy as np

def sigma_xy(m, mu=0.0):
    return 0.0
```

```python solution
import numpy as np

sx, sy, sz = np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])

def sigma_xy(m, mu=0.0):
    u = (np.arange(4000) + 0.5) / 4000                  # k = u/(1-u) covers 0..infinity
    k, jac = u / (1 - u), 1 / (1 - u) ** 2 / 4000
    H = k[:, None, None] * sx + m * sz
    e, v = np.linalg.eigh(H)
    vh = v.conj().transpose(0, 2, 1)
    X, Y = vh @ sx @ v, vh @ sy @ v
    om = -2 * (X[:, 0, 1] * Y[:, 1, 0]).imag / (e[:, 0] - e[:, 1]) ** 2     # lower band; the upper one is opposite
    f = (e[:, 0] < mu).astype(float) - (e[:, 1] < mu)
    return -np.sum(f * om * k * jac)
```

```python tests
import numpy as np
s = sigma_xy(0.5)
check_close(abs(s), 0.5, "in the gap: half a quantum", tol=2e-3)
check_close(sigma_xy(-0.5), -s, "sign of the mass", tol=1e-6)
check_close(abs(sigma_xy(0.5, 1.0)), 0.25, "in the band: m / 2 mu", tol=2e-3)
```

**Line by line.**

- $\frac{2\pi k\dd k}{2\pi}$ from the angular integral leaves `k * jac`.
- One cone gives ±½. A lattice always has cones in pairs or a compensating mass elsewhere, and the sum is an integer.
:::

:::quiz multi
Measured anomalous Hall conductivity as a function of impurity content allows one to separate mechanisms. Which scaling laws hold?
- [x] Skew scattering: $\sigma_{xy}\propto\sigma_{xx}$
- [x] Intrinsic: $\sigma_{xy}$ independent of $\sigma_{xx}$
- [x] Side jump: independent of $\sigma_{xx}$ as well
- [ ] Intrinsic: $\sigma_{xy}\propto\sigma_{xx}^2$
> So a plot of $\sigma_{xy}$ against $\sigma_{xx}$ isolates skew scattering, but intrinsic and side jump need theory or temperature dependence to be told apart.
:::

## This module on one page

- $\sigma$ from the current–current function; bubble $\int A\,A$ gives $ne^2\tau/m$.
- Vertex ladder: $\tau\to\tau_{tr}$. Zero for isotropic scattering without spin–orbit coupling.
- Crossed ladders: weak localisation.
- Interband part: Berry curvature, spin and orbital Hall, torques. Side jump = ladder.

| Common mistake | Better |
|---|---|
| "Bubble with constant Γ" for spin Hall in a Rashba system | Add the ladder: it can cancel all |
| Counting $\frac{\hbar}{\tau}$ as $\Im\Sigma$ | $\frac\hbar\tau=2\lvert\Im\Sigma\rvert$ |

## Challenge questions

**1.** Why must the dc spin Hall conductivity of the infinite Rashba gas vanish?

:::answer
The time derivative of the in-plane spin is proportional to the spin current: from $H_R=\alpha(\sigma_xk_y-\sigma_yk_x)$ follows $\dot s_y\propto\alpha\,j^z_y$. In a stationary state $\langle\dot s_y\rangle=0$, so $\langle j^z_y\rangle=0$. The bubble violates this operator identity, the ladder restores it. The argument fails if spins relax by other means (magnetic impurities, $k$-dependent or cubic coupling, sample edges).
:::

**2.** Estimate $\Im\Sigma$ for copper at room temperature from $\rho=1.7\,\mu\Omega$ cm.

:::answer
$\tau_{tr}=\frac{m}{ne^2\rho}=2.5\cdot10^{-14}$ s with $n=8.5\cdot10^{28}$ m⁻³. $\frac{\hbar}{2\tau}=\frac{0.658}{2\cdot25}$ eV $=13$ meV. The high-temperature phonon formula $\pi\lambda k_BT$ with $\lambda=0.13$ gives 10 meV, consistent.
:::

## Plan your project: a vertex correction that kills the effect

Rashba gas $H=\frac{k^2}2+\alpha(\sigma_xk_y-\sigma_yk_x)$, $\mu=1$, $\alpha=0.3$, point impurities in Born approximation. Compute $\sigma_{xx}$ and the spin Hall conductivity $\sigma^{z}_{yx}$ from the $G^RG^A$ bubble, and with the ladder. Check that the bubble gives $\frac{e}{8\pi}$ for weak disorder.

**Plan before you code.** $\hat\Sigma=-\ii\gamma$ (scalar when both bands are occupied). $\sigma_{ab}=\frac1{2\pi}\int\frac{\dd^2k}{(2\pi)^2}\operatorname{Tr}[j_aG^R\tilde v_bG^A]$ and $\tilde v=v+n_iu^2\int\frac{\dd^2k}{(2\pi)^2}G^A\,\tilde v\,G^R$ (order of $G$ from the trace). Only a constant $2\times2$ matrix has to be found.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

s0, sx, sy, sz = np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])
mu, al = 1.0, 0.3
nphi = 32
phi = 2 * np.pi * np.arange(nphi) / nphi

def transport(nu2):
    """nu2 = n_i u^2. Returns sigma_xx, spin Hall (bubble), spin Hall (with ladder), gamma."""
    gamma = nu2 / 2                                            # golden rule: pi * nu2 * (density of states 1/2 pi per spin)
    # radial grid, dense near both Fermi circles
    x = np.linspace(-1, 1, 6001)
    kF = [np.sqrt(2 * mu + al**2) - al, np.sqrt(2 * mu + al**2) + al]
    s = np.unique(np.concatenate([np.linspace(1e-4, 6, 4001)] + [q + gamma * np.sinh(8 * x) / np.sqrt(2) for q in kF]))
    k = s[(s > 0) & (s < 6)]
    w = np.gradient(k)
    KX, KY = np.outer(k, np.cos(phi)).ravel(), np.outer(k, np.sin(phi)).ravel()
    W = np.outer(w * k, np.full(nphi, 1 / nphi)).ravel() / (2 * np.pi)
    m = lambda f, s_: f[:, None, None] * s_
    one = np.ones_like(KX)
    H = m((KX**2 + KY**2) / 2, s0) + al * (m(KY, sx) - m(KX, sy))
    for _ in range(30):                                        # self-consistent Born: Sigma = nu2 * sum G
        GR = np.linalg.inv(m((mu + 1j * gamma) * one, s0) - H)
        gamma = 0.5 * gamma - 0.5 * nu2 * np.einsum("i,ijj->", W, GR).imag / 2
    GA = GR.conj().transpose(0, 2, 1)
    vx = m(KX, s0) - al * m(one, sy)
    jz = m(KY, sz) / 2                                         # spin current {s_z/2, v_y}/2
    avg = lambda M: np.einsum("i,ijk->jk", W, M)
    corr = lambda A, V: np.einsum("i,ijk,ikj->", W, A, GR @ V @ GA).real / (2 * np.pi)
    basis = [s0, sx, sy, sz]                                   # vertex = vx + sum c_i basis_i
    L = np.array([[np.trace(b.conj().T @ avg(GR @ a @ GA)) / 2 for a in basis] for b in basis]) * nu2
    r = np.array([np.trace(b.conj().T @ avg(GR @ vx @ GA)) / 2 for b in basis]) * nu2
    c = np.linalg.lstsq(np.eye(4) - L, r, rcond=1e-8)[0]
    dress = vx + sum(ci * b for ci, b in zip(c, basis))
    return corr(vx, vx), corr(vx, dress), corr(jz, vx), corr(jz, dress), gamma, c[2].real

n = (mu + al**2) / np.pi                                       # electron density of the Rashba gas
print("expected spin Hall bubble in the clean limit: 1/8 pi =", round(1 / 8 / np.pi, 5))
print(" gamma     sigma_xx/(n tau)     sigma_xx with ladder   spin Hall bubble   spin Hall + ladder   change of the spin vertex / alpha")
for nu2 in (0.2, 0.1, 0.04, 0.02):
    a, a2, b, b2, g, c = transport(nu2)
    tau = 1 / (2 * g)
    print(f"{g:.4f}      {a/(n*tau):7.4f}               {a2/(n*tau):7.4f}             {b:8.5f}          {b2:9.6f}              {c/al:7.4f}")
```

The program prints:

```text
expected spin Hall bubble in the clean limit: 1/8 pi = 0.03979
 gamma     sigma_xx/(n tau)     sigma_xx with ladder   spin Hall bubble   spin Hall + ladder   change of the spin vertex / alpha
0.0970       1.0080                1.0469             -0.03788          -0.000222               0.9941
0.0492       0.9833                1.0238             -0.03929          -0.000113               0.9971
0.0199       0.9685                1.0096             -0.03972          -0.000046               0.9989
0.0100       0.9636                1.0048             -0.03977          -0.000023               0.9994
```

**Line by line.**

- `gamma` is iterated with the same $G$ that enters the ladder. This is essential: the Ward identity needs matching approximations.
- The vertex correction is a constant matrix, since impurities are point-like. Its $\sigma_y$ component is found from a $4\times4$ linear system. (`lstsq` handles the density component, which is singular, a sign of charge conservation.)
- The bubble gives $\frac{1}{8\pi}$ (in units of $e$, up to the sign convention) for weak disorder, the "universal" spin Hall conductivity of 2004.
- With the ladder the result is zero at *every* disorder strength. The dressed vertex has lost exactly the spin part of the velocity: $\tilde v_x=k_x$.
- The charge conductivity changes by a few per cent only.
- Moral: constant-$\Gamma$ bubbles are a first guess. In systems where the velocity contains spin or orbital operators check the ladder.
:::

**Going further.** Add $\beta k^3$ terms or a magnetic exchange field along $z$, and see a finite spin Hall or anomalous Hall effect come back.

## The research frontier

Vertex corrections for realistic alloys (KKR–CPA with vertex, supercell Kubo) decide about spin and orbital Hall angles. For orbital currents their role is under debate: whether orbital Hall effects survive disorder in simple models is an open question with several opposite results.

**Read next.** Module 26: response beyond the linear regime.

## Sixteen books, one chapter

:::merge
all: Response functions are two-particle functions. A bubble plus the ladder that matches Σ gives the right conductivity.
bruus 6:25.1,25.2; 16:25.2,25.3,25.4 | explains Kubo's formula and conductivity diagrams most clearly.
mahan 3:25.1; 8:25.2,25.3; 9:25.2 | gives dc and optical conductivities, with force–force correlation functions and many scattering mechanisms.
coleman 9:25.1; 10:25.2,25.3,25.4 | derives diffusion and weak localisation.
agd 3:25.3 | calculates residual resistance with the cross technique.
economou 8:25.1,25.2,25.3; 9:25.4 | uses one-particle Green's functions for conductivity and CPA vertex corrections.
fetter 5:25.1; 9:25.1 | treats linear response to external fields.
altland 7:25.1,25.2; 8:25.5 | derives response from the field integral and connects Hall conductivity with topology.
stefanucci 13:25.1,25.3 | relates response, vertices and the choice of self-energy.
martin 5:25.1; 14:25.2 | concentrates on optical response.
negele 5:25.1 | defines response functions carefully.
pines 2:25.1 | builds linear response on physical arguments.
kadanoff 6:25.1 | shows which approximations respect conservation laws.
differ: Units (e²/h or e²/ħ), and the sign of Berry curvature. Check with a two-band model.
:::

**Further reading on this topic**

:::books
bruus | Chapter 16 | Diagrams for conductivity
nagaosa | Theory sections | Anomalous Hall effect in all languages
:::
