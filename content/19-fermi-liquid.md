---
title: "Fermi Liquids and Luttinger's Theorem"
part: Part IV · Strong Correlation
focus: ★★★ Core
time: 7 h
summary: Why 10²³ strongly interacting electrons behave like free ones. Landau's argument in terms of Σ; quasiparticles, weight and mass; Luttinger's theorem and what it protects; Landau parameters and response; zero sound; resistivity and the Kadowaki–Woods ratio; the self-energy near the Fermi surface; and how the theory fails. Project - Luttinger's theorem tested with good and bad self-energies.
tag: The most important exact statements about Σ at low energy, and a test that catches bad approximations.
first: 1,2,3,5
---

In metals the Coulomb energy is as large as the kinetic energy. Yet specific heat, susceptibility and quantum oscillations look like those of a free gas with changed numbers. Landau explained why in 1956, and the self-energy tells it in a few lines.

:::start
plain: A busy city has millions of interacting people, yet the traffic can be described by cars. A car isn't a person, it's a person with a tonne of steel around. But there is exactly one per driver, so counting works. Quasiparticles are electrons with their cars.
can: state the form of Σ in a Fermi liquid
can: count electrons from a Fermi surface
can: relate Landau parameters to experiments
words: Fermi liquid, quasiparticle, Luttinger's theorem, Fermi surface, Landau parameter, zero sound, Kadowaki–Woods ratio, non-Fermi liquid
:::

## 19.1 The form of Σ

Module 10 showed that phase space suppresses collisions as $\omega^2+(\pi T)^2$ in *second* order. Luttinger showed the same for every order. So for small $\omega,T$

$$\Sigma(\mathbf k,\omega)=\Sigma(\mathbf k_F,0)+\frac{\partial\Sigma}{\partial k}(k-k_F)+\left(1-\frac1Z\right)\omega-\ii C\left[\omega^2+(\pi T)^2\right]$$

and

$$G\approx\frac{Z}{\omega-v_F^*(k-k_F)+\ii ZC\omega^2}+G_{inc}.$$

The quasiparticle's width vanishes *faster* than its energy: near the Fermi surface it's as good as a free particle. The argument needs only: a Fermi surface, no symmetry breaking, and convergence of the expansion in the sense of continuity ("adiabatic").

| | |
|---|---|
| **Scenario** | any metal at low energy, normal state, dimension > 1 |
| **Self-energy** | real, linear part (mass); $\omega^2$ imaginary part |
| **Tests** | $T^2$ resistivity, $\gamma T$ specific heat, step $Z$ in $n_{\mathbf k}$ |
| **Fails** | one dimension, critical points, strong long-range gauge fields |

## 19.2 Luttinger's theorem

The interacting Fermi surface is where $G(\mathbf k,0)$ changes sign through infinity: $\mu-\epsilon_{\mathbf k}-\Sigma(\mathbf k,0)=0$. **The volume it encloses is fixed by the density**:

$$n=2\int\frac{\dd^dk}{(2\pi)^d}\,\theta\big(\mu-\epsilon_{\mathbf k}-\Re\Sigma(\mathbf k,0)\big).$$

Interactions may deform the surface, but not change its volume. The proof uses $\Sigma=\delta\Phi/\delta G$ (module 15), so conserving approximations obey it.

Consequences:

- Quantum oscillations count electrons in the most correlated metals, including the $f$ electrons of heavy fermions.
- If $\Sigma$ depends only on frequency (DMFT), $\mu-\Sigma(0)=\mu_0(n)$, the free value, and even the *height* of the density of states at the Fermi level is that of the free system.

:::widget luttinger
:::

:::exercise Count electrons from a self-energy
Square lattice, $\Re\Sigma(\mathbf k,0)=a+b\,(\cos k_x+\cos k_y)$. Write `luttinger_count(mu, a, b)`, and `mu_for(n, a, b)` that finds $\mu$.

```python starter
import numpy as np

k = 2 * np.pi * (np.arange(600) + 0.5) / 600
g = np.cos(k)[:, None] + np.cos(k)

def luttinger_count(mu, a, b):
    return 2 * np.mean(-2 * g < mu)

def mu_for(n, a, b):
    return 0.0
```

```python solution
import numpy as np

k = 2 * np.pi * (np.arange(600) + 0.5) / 600
g = np.cos(k)[:, None] + np.cos(k)

def luttinger_count(mu, a, b):
    return 2 * np.mean(-2 * g + a + b * g < mu)

def mu_for(n, a, b):
    lo, hi = -20.0, 20.0
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if luttinger_count(m, a, b) < n else (lo, m)
    return lo
```

```python tests
check_close(luttinger_count(1.0, 1.0, 0.3), 1.0, "half filling: mu = a", tol=1e-2)
m0, m1 = mu_for(0.8, 0, 0), mu_for(0.8, 0.5, 0.4)
check_close((m1 - 0.5) / m0, 1.6 / 2, "same surface, scaled band", tol=1e-2)
check_close(luttinger_count(m1, 0.5, 0.4), 0.8, "same count", tol=1e-3)
```

**Line by line.**

- A term in $\Sigma$ with the shape of the band only rescales the hopping. The Fermi surface stays exactly the same.
- With other shapes the surface deforms, for example towards nesting, at constant volume.
:::

:::quiz single
In a heavy-fermion metal the $f$ electrons are 95 % localised in space. Quantum oscillations at low temperature show a Fermi volume that
- [ ] excludes them
- [x] includes them
- [ ] is zero
- [ ] contains 5 % of them
> Luttinger's theorem counts all electrons that take part in the Fermi liquid, however heavy.
:::

## 19.3 Landau parameters

Quasiparticles still interact: changing the occupation of one shifts the energies of others, $\delta\epsilon_{\mathbf k}=\sum f_{\mathbf{kk'}}\delta n_{\mathbf k'}$. With dimensionless angular averages $F_l^{s,a}$ (symmetric and antisymmetric in spin):

$$\frac{m^*}m=1+\frac{F_1^s}3,\qquad\frac{\kappa}{\kappa_0}=\frac{m^*/m}{1+F_0^s},\qquad\frac{\chi_s}{\chi_{s0}}=\frac{m^*/m}{1+F_0^a}.$$

(First relation: only with Galilean invariance.) Helium-3 at low pressure: $m^*/m=2.8$, $F_0^s=9.3$, $F_0^a=-0.70$: heavy, almost incompressible, nearly ferromagnetic. $F<-(2l+1)$ means instability (Pomeranchuk).

**Zero sound**: at low $T$ collisions are too rare for ordinary sound, but the Fermi surface can oscillate as a whole. In diagrams: a pole of the particle–hole ladder. Velocity $s=c/v_F$ from $\frac s2\ln\frac{s+1}{s-1}-1=\frac1{F_0^s}$.

:::exercise Helium-3
Write `he3(F0s, F1s, F0a)` that returns $(m^*/m,\ \kappa/\kappa_0,\ \chi/\chi_0)$, and `zero_sound(F0)` that solves for $s>1$.

```python starter
import numpy as np

def he3(F0s, F1s, F0a):
    return 1.0, 1.0, 1.0

def zero_sound(F0):
    return np.sqrt(F0 / 3)
```

```python solution
import numpy as np

def he3(F0s, F1s, F0a):
    m = 1 + F1s / 3
    return m, m / (1 + F0s), m / (1 + F0a)

def zero_sound(F0):
    f = lambda s: 0.5 * s * np.log((s + 1) / (s - 1)) - 1 - 1 / F0       # falls with s
    lo, hi = 1 + 1e-15, 100.0
    for _ in range(200):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    return lo
```

```python tests
import numpy as np
r = he3(9.30, 5.39, -0.695)
check_close(r, (2.797, 0.2715, 9.17), "helium-3 at zero pressure", tol=1e-2)
check(zero_sound(9.3) > np.sqrt((1 + 9.3) / 3), "faster than ordinary sound")
check_close(zero_sound(200.0) / np.sqrt(200 / 3), 1.0, "strong repulsion: s = sqrt(F0/3)", tol=0.01)
```

**Line by line.**

- The susceptibility is nine times that of the free gas. Only a factor 2.8 comes from the mass.
- For weak interaction $s\to1$ exponentially closely. The starter's value would lie inside the continuum, where the mode is damped.
:::

## 19.4 Transport

Collisions with $\omega^2+\pi^2T^2$ give $\rho=\rho_0+AT^2$ if the lattice can take up momentum (umklapp). Since both $A$ and $\gamma^2$ go like $m^{*2}$, their ratio is roughly universal: **Kadowaki–Woods**, $A/\gamma^2\approx10^{-5}\,\mu\Omega\,$cm (mol K/mJ)² for many heavy fermions, over four orders of magnitude in $A$.

:::quiz single
An optical experiment on a Fermi liquid finds $\frac1\tau\propto(\hbar\omega)^2+p\,(\pi k_BT)^2$. Which $p$ is expected if only electron–electron collisions count?
- [ ] 1
- [x] 4
- [ ] 2
- [ ] 0
> The one-particle self-energy has $p=1$. The conductivity averages two self-energies at energies shifted by $\hbar\omega$, and this gives 4. Measured values closer to 1 to 2 hint at elastic scattering from resonant centres.
:::

## 19.5 When it fails

- **One dimension**: particle and hole always move together; Luttinger liquid (module 24).
- **Quantum critical points**: a soft boson gives $\Im\Sigma\sim\omega^{2/3}$ (2D ferromagnet), $\omega^{1/2}$ at hot spots, or $\omega$.
- **Luttinger surfaces**: if $\Sigma(\mathbf k,0)$ has a pole, $G$ changes sign through *zero*. The count can then include surfaces of zeros, as in the pseudogap phase or Mott insulators. Whether the theorem holds there is debated, and counterexamples exist.
- **Fractionalised phases** can have a small Fermi surface plus topological order.

:::quiz multi
Which findings speak against a Fermi liquid?
- [ ] $m^*/m=100$
- [x] Resistivity linear in $T$ down to 1 K far below the Debye temperature
- [x] $\Im\Sigma\propto|\omega|$ at low energy
- [ ] $Z=0.01$
> A small $Z$ or a large mass is allowed. It only reduces the energy window of the theory. Heavy fermions below 1 K are excellent Fermi liquids.
:::

:::quiz single
The width of a peak falls linearly with its energy, $\Gamma\approx\omega$. Is it a quasiparticle?
- [ ] Yes, a good one
- [x] No, its energy is never large compared with its width
- [ ] Yes, if $Z=1$
- [ ] Only in three dimensions
> For a quasiparticle the width must vanish faster than the energy.
:::

## This module on one page

- $\Im\Sigma\propto\omega^2+(\pi T)^2$ to all orders. $m^*/m\ge1/Z$ effects from $\partial_\omega\Sigma$, and $\partial_k\Sigma$ changes the velocity.
- Luttinger: the volume of the Fermi surface is fixed.
- Local $\Sigma$: $\mu-\Sigma(0)=\mu_0$ and pinned density of states.
- Landau parameters: mass, compressibility, spin susceptibility, zero sound.
- Fails in 1D, at critical points, with poles of $\Sigma$ at $\omega=0$.

| Common mistake | Better |
|---|---|
| "Strong interaction, so no Fermi liquid" | Strength doesn't matter, phase space does |
| Using Luttinger's count with a gap at $E_F$ | There, zeros of $G$ matter |

## Challenge questions

**1.** Why is the density of states at $E_F$ not enhanced by $1/Z$ in tunnelling, although the mass is larger?

:::answer
$\rho(0)=\int\rho_0(\epsilon)\,Z\,\delta(Z(\mu-\Sigma(0)-\epsilon))\dd\epsilon=\rho_0(\mu-\Sigma(0))$. The factor $Z$ from the weight cancels $1/Z$ from the flat band. Specific heat counts *states* without weight, therefore it is enhanced.
:::

**2.** Estimate the temperature range of the $T^2$ law in a heavy fermion with $m^*=200m$.

:::answer
The effective Fermi temperature is $T_F^*\approx T_F/200\approx250$ K for $T_F=5\cdot10^4$ K, often less (10 to 50 K, the Kondo scale). The law holds for $T\lesssim0.1T_F^*$, so up to some kelvin.
:::

## Plan your project: Luttinger's theorem as a test

On the Bethe lattice ($D=1$) with $U=1.5$ and $n=0.8$, $T=0.01$: compute $\Sigma$ from (a) self-consistent second order, (b) Hubbard I. For each compare $\mu-\Re\Sigma(0)$ with the free $\mu_0$ and the density of states at the Fermi level with the free one. Fit the low-frequency form.

**Plan before you code.** Local problem: transforms from the library. Adjust $\mu$ for the density in each iteration. Hubbard I: $\Sigma=\frac{Un}{2}+\frac{U^2\frac n2(1-\frac n2)}{z+\mu-U(1-\frac n2)}$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

U, n, T = 1.5, 0.8, 0.01
beta = 1 / T; wn = mb.matsubara(beta, 2048); iw = 1j * wn; m = n / 2

def density(z_minus_sigma, second):                      # sum with two tail terms
    G = mb.bethe(z_minus_sigma)
    return 0.5 + 2 / beta * np.sum(G.real - (second / iw**2).real) + second * (-beta / 4), G

def find_mu(S):
    lo, hi = -3.0, 4.0
    for _ in range(60):
        x = (lo + hi) / 2
        d, G = density(iw + x - S, -(x - U * m))
        lo, hi = (x, hi) if d < m else (lo, x)
    return x, G

mu0, _ = find_mu(U * m + 0 * iw); mu0 -= U * m
print(f"free electrons with n = {n}: mu0 = {mu0:.4f}, density of states {2/np.pi*np.sqrt(1-mu0**2):.4f}")

S = U * m + 0 * iw                                        # (a) self-consistent second order
for _ in range(60):
    mu, G = find_mu(S)
    d = mb.bethe(iw + mu0)                                # transform the difference to a known function
    e = np.linspace(-1, 1, 4001); r = 2 / np.pi * np.sqrt(1 - e * e) * (e[1] - e[0])
    tau = np.linspace(0, beta, 4097)
    g0 = -(r[:, None] * np.exp(-(e[:, None] - mu0) * np.where(e[:, None] > mu0, tau, tau - beta))
           / (1 + np.exp(-beta * abs(e[:, None] - mu0)))).sum(0)
    g = g0 + 2 / beta * ((G - d)[:400] @ np.exp(-1j * np.outer(wn[:400], tau))).real
    S = 0.5 * S + 0.5 * (U * m + mb.tau_to_iw(U**2 * g**2 * g[::-1], beta, 2048))
mu, G = find_mu(S)

def report(name, mu, S):
    re0 = S[0].real - (S[1].real - S[0].real) / (wn[1]**2 - wn[0]**2) * wn[0]**2      # even in w: extrapolate
    x = mu - re0
    print(f"{name:26s} mu - Re Sigma(0) = {x:7.4f}  (free {mu0:.4f})   density of states "
          f"{2/np.pi*np.sqrt(max(0, 1-x*x)):.4f}")

print()
report("(a) second order", mu, S)
print(f"     Z = {1/(1-S[0].imag/wn[0]):.3f},  Im Sigma(i w_n)/w_n for n = 0,1,2:", np.round(S[:3].imag / wn[:3], 4))

find = lambda x: U * m + U**2 * m * (1 - m) / (iw + x - U * (1 - m))                  # (b) Hubbard I
lo, hi = -3.0, U / 2
for _ in range(60):
    x = (lo + hi) / 2
    d, _ = density(iw + x - find(x), -(x - U * m))
    lo, hi = (x, hi) if d < m else (lo, x)
report("(b) Hubbard I", x, find(x))
```

The program prints:

```text
free electrons with n = 0.8: mu0 = -0.1578, density of states 0.6286

(a) second order           mu - Re Sigma(0) = -0.1578  (free -0.1578)   density of states 0.6286
     Z = 0.645,  Im Sigma(i w_n)/w_n for n = 0,1,2: [-0.5512 -0.4852 -0.4399]
(b) Hubbard I              mu - Re Sigma(0) =  0.1161  (free -0.1578)   density of states 0.6323
```

**Line by line.**

- `density` subtracts two terms of the tail and adds their known sums, $\frac12$ and $-\frac{\beta}{4}\times$ coefficient.
- `g0` is the exact free $G(\tau)$, written so that no exponential overflows. Only a small, quickly decaying difference is transformed numerically.
- (a) comes from a functional $\Phi$: $\mu-\Sigma(0)$ equals the free chemical potential to three digits, and the density of states is pinned, although $Z$ is well below 1. The third digit deviates because $T$ isn't zero.
- (b) violates the theorem badly: its Fermi surface has the wrong volume. Hubbard I is a theory of the Mott insulator and of high temperature, not of a metal (module 23).
:::

**Going further.** Do the same with bare second-order theory and see a small violation.

## The research frontier

Clean "strange metals" with linear resistivity, small Fermi surfaces in heavy fermions, and topological proofs of Luttinger's theorem that include fractionalised phases are active topics.

**Read next.** Module 20: one magnetic atom in a Fermi liquid.

## Sixteen books, one chapter

:::merge
all: Quasiparticles near the Fermi surface live long, have weight Z, and enclose a fixed volume in momentum space.
agd 1:19.1,19.3; 4:19.1,19.2,19.3 | contains Landau's theory together with its microscopic proof from diagrams.
mattuck 8:19.1; 11:19.1,19.2 | explains the existence of the Fermi surface by self-consistent renormalisation.
bruus 15:19.1,19.3,19.4 | gives the semiclassical theory and a careful count of phase space.
coleman 6:19.1,19.3,19.4; 8:19.2 | is the best modern treatment, with helium-3.
mahan 11:19.3 | collects data on helium-3 and its parameters.
fetter 5:19.3; 14:19.1 | derives zero sound and discusses liquid helium.
altland 5:19.1 | shows Fermi liquids in field theory.
stefanucci 6:19.1; 11:19.2; 15:19.1 | proves Luttinger–Ward statements and the behaviour of quasiparticles.
martin 3:19.5; 7:19.1; 8:19.2 | discusses the meaning of the theorem for Mott insulators.
negele 6:19.1,19.3 | gives a compact chapter on Landau's theory.
pines 1:19.1,19.3; 2:19.3 | is the best physical explanation of quasiparticles and zero sound.
kadanoff 11:19.1 | derives Landau's equations from Green's functions.
wen 5:19.1 | presents Fermi liquids as a field theory of the Fermi surface.
differ: Definition of F (some books use Z = F/(2l+1)) and density of states of one or two spins in it.
:::

**Further reading on this topic**

:::books
agd | Chapter 4 | The microscopic foundation
coleman | Chapter 6 | Physical picture and helium-3
:::
