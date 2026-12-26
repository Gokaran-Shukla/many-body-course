---
title: "Second Order: the First Collisions"
part: Part II · Self-Energies, One by One
focus: ★★★ Core
time: 7 h
summary: Lifetimes from electron–electron collisions. The second-order diagrams in time and in frequency; counting phase space and the ω² + π²T² law; the dimer, where second order is exact; bare against self-consistent propagators; the local and the momentum-dependent second-order self-energy on lattices by Fourier transforms; Coulomb divergence; and range of validity. Project - second order for the dimer and the two-dimensional Hubbard model.
tag: Scenario 4. An electron knocks another one out of the Fermi sea. This costs energy, takes weight and limits its life.
first: 1,2,3,5
---

Second order is the first approximation with real many-body physics in it: an imaginary part, a quasiparticle weight, heavier mass. For weak short-range interactions it's all you need. And it's a building block for stronger methods such as iterated perturbation theory.

:::start
plain: Roll a billiard ball into a full rack: it knocks another ball out and loses energy. If the table is almost at rest and your ball is slow, there are very few collisions that are allowed. Slow electrons near the Fermi level live long for the same reason.
can: write down and evaluate the second-order self-energy
can: explain the law of ω² and T²
can: program it with fast Fourier transforms
words: second Born approximation, particle–hole pair, phase space, quasiparticle lifetime, self-consistency, fast Fourier transform, half filling
:::

## 10.1 The recipe

| | |
|---|---|
| **Scenario** | weak, short-range interaction $U$ |
| **Diagram** | bubble (and exchange, which vanishes for the Hubbard model) |
| **Self-energy** | $\Sigma_\sigma(1,2)=-U^2\,G_\sigma(1,2)\,G_{\bar\sigma}(1,2)\,G_{\bar\sigma}(2,1)$ |
| **Valid** | $U$ below about half the bandwidth; no nearby order |
| **Cost** | fast Fourier transforms only |

:::feyn Electron in, electron out, and in between two electrons and a hole
g 0 1.6 1 1.6
. 1 1.6
g 1 1.6 4 1.6
. 4 1.6
g 4 1.6 5 1.6
w 1 1.6 1 0.5
w 4 1.6 4 0.5
g 1 0.5 4 0.5 0.35
g 4 0.5 1 0.5 0.35
:::

In space and imaginary time it is a plain product. For real frequencies the frequency sums give

$$\Sigma^{(2)}_k(\omega)=\frac{U^2}{N^2}\sum_{pq}\frac{f_1f_2(1-f_3)+(1-f_1)(1-f_2)f_3}{\omega+\ii0^+-\xi_1-\xi_2+\xi_3},$$

with $1=k+q$, $2=p-q$, $3=p$. The denominator holds the energy of the intermediate state: **two particles and a hole**. The numerator says which are allowed.

## 10.2 Phase space

At $T=0$ an electron at energy $\omega>0$ can only end in states between 0 and $\omega$, and lift a second one from at most $\omega$ below. Two free energies, each limited by $\omega$:

$$-\Im\Sigma(\omega)\propto\int_0^\omega\dd\xi_1\int_0^{\omega-\xi_1}\dd\xi_2=\frac{\omega^2}2,\qquad\text{and in general}\quad-\Im\Sigma=C\left[\omega^2+(\pi T)^2\right].$$

For a momentum-independent matrix element $C=\frac{\pi}{2}U^2\rho_F^3$. At the Fermi surface electrons live *forever* at $T=0$, however strong the collision. That's the foundation of Landau's theory (module 19). At a van Hove point or with nested Fermi surfaces the count fails, and $\Im\Sigma\sim\omega$ instead.

:::widget phase
:::

:::exercise ω² and T² from numbers
For a constant density of states $\rho$ per spin, write `im_sigma(w, T, U, rho)` that evaluates $-\pi U^2\rho^3\int\dd\xi_1\dd\xi_2\,[f_1f_2(1-f_3)+(1-f_1)(1-f_2)f_3]$ with $\xi_3=\xi_1+\xi_2-\omega$ on a grid.

```python starter
import numpy as np

def im_sigma(w, T, U=1.0, rho=1.0):
    return -np.pi / 2 * U**2 * rho**3 * w**2
```

```python solution
import numpy as np

def im_sigma(w, T, U=1.0, rho=1.0):
    L = 40 * T + 2 * abs(w)
    x = np.linspace(-L, L, 1201); h = x[1] - x[0]
    f = lambda e: 1 / (np.exp(np.clip(e / T, -500, 500)) + 1)
    a, b = x[:, None], x[None]
    f1, f2, f3 = f(a), f(b), f(a + b - w)
    return -np.pi * U**2 * rho**3 * h * h * np.sum(f1 * f2 * (1 - f3) + (1 - f1) * (1 - f2) * f3)
```

```python tests
import numpy as np
C = np.pi / 2
check_close(im_sigma(0.5, 0.005), -C * (0.25 + (np.pi * 0.005) ** 2), "low temperature: w^2", tol=5e-3)
check_close(im_sigma(0.0, 0.1), -C * (np.pi * 0.1) ** 2, "at the Fermi level: (pi T)^2", tol=2e-3)
check_close(im_sigma(0.3, 0.1), -C * (0.09 + (np.pi * 0.1) ** 2), "both together", tol=2e-3)
```

**Line by line.**

- The two products are the decay of an electron and the filling of a hole. Together they have a smooth temperature law.
- The integral is $\frac{\omega^2+\pi^2T^2}2$ exactly: a small jewel that can be proved with a contour.
:::

:::quiz single
An electron 10 meV above the Fermi level lives 100 times longer than one at
- [ ] 20 meV
- [ ] 50 meV
- [x] 100 meV
- [ ] 1 eV
> The rate goes as the square of the energy, at temperatures well below both.
:::

## 10.3 The dimer: exact by luck

For the half-filled dimer at $T=0$ the only intermediate state that the bonding electron can reach consists of two electrons in the antibonding orbital and a hole in the bonding one, energy $t+t+t=3t$:

$$\Sigma_b=\frac U2+\frac{U^2/4}{\omega-3t}.$$

This is the *exact* self-energy (module 3). All higher orders cancel! For the atom the same happened. So second order with the **bare** $G_0$ interpolates between weak coupling and the atomic limit *at half filling*, an accident of particle–hole symmetry that IPT exploits.

Now insert the *self-consistent* $G$. It satisfies conservation laws, but the result for the dimer becomes worse: the sharp poles smear into many, and the gap at large $U$ is wrong.

:::quiz single
What is the general lesson from the dimer about self-consistency?
- [x] Diagrams of different kinds cancel each other; dressing the lines without adding the vertex corrections of the same order can spoil the balance
- [ ] The dimer has no correlation
- [ ] Self-consistency is always wrong
- [ ] $G_0$ is always better
> Self-consistency brings conservation of particle number, energy and momentum. In transport that is indispensable. For spectra it may hurt.
:::

## 10.4 Lattices with Fourier transforms

On a lattice with $N$ momenta and $M$ time points the convolution over $\mathbf p,\mathbf q$ would cost $N^3$. In real space it is a product:

$$\Sigma(\mathbf r,\tau)=-U^2\,G(\mathbf r,\tau)^2\,G(-\mathbf r,-\tau)=U^2\,G(\mathbf r,\tau)^2\,G(\mathbf r,\beta-\tau).$$

(The last step uses $G(-\tau)=-G(\beta-\tau)$ and inversion symmetry.) Algorithm: $G(\mathbf k,\ii\omega)\to G(\mathbf k,\tau)\to G(\mathbf r,\tau)\to\Sigma(\mathbf r,\tau)\to\Sigma(\mathbf k,\tau)\to\Sigma(\mathbf k,\ii\omega)$. With infinitely many neighbours only $\mathbf r=0$ contributes: the self-energy becomes **local**, the entry to DMFT.

:::exercise Local second order
Write `sigma_loc(G, U, beta)` for a local $G(\ii\omega_n)$, $n\ge0$, using `mb.iw_to_tau` and `mb.tau_to_iw`, and check it for the Hubbard atom.

```python starter
import numpy as np, mb

def sigma_loc(G, U, beta, ntau=2000):
    tau, g = mb.iw_to_tau(G, beta, ntau)
    return mb.tau_to_iw(U**2 * g**3, beta, len(G))
```

```python solution
import numpy as np, mb

def sigma_loc(G, U, beta, ntau=2000):
    tau, g = mb.iw_to_tau(G, beta, ntau)
    return mb.tau_to_iw(U**2 * g**2 * g[::-1], beta, len(G))
```

```python tests
import numpy as np, mb
beta = 10.0; wn = mb.matsubara(beta, 400)
S = sigma_loc(1 / (1j * wn), 2.0, beta)
check_close(S[:5], 4.0 / (4j * wn[:5]), "atom: U^2/4iw", tol=1e-6)
S = sigma_loc(1 / (1j * wn - 0.5), 2.0, beta)
n = mb.fermi(0.5, beta)
check_close((1j * wn[300] * S[300]).real, 4 * n * (1 - n), "tail U^2 n(1-n)", tol=1e-3)
```

**Line by line.**

- `g[::-1]` is $G(\beta-\tau)$ on the even grid.
- The starter uses $G(\tau)^3$: at half filling the same function, since there $G(\tau)=G(\beta-\tau)$. Away from it the error shows.
:::

## 10.5 Coulomb trouble

For the electron gas with $V=4\pi e^2/q^2$ the bubble diagram contains $V^2\sim1/q^4$, and the integral over small $q$ diverges. Every order diverges, worse and worse. This signals that the physics is different: other electrons *screen* the force at long distance. One must sum the most divergent diagram of each order first. This is the next module.

:::quiz multi
Second-order theory for a Hubbard model with bandwidth $W$ is reliable when
- [ ] $U\gg W$
- [x] $U\ll W$ and temperature isn't too low near an instability
- [ ] the Fermi surface is perfectly nested and $T\to0$
- [x] at half filling with IPT, qualitatively even for large $U$
> Nesting makes the bubble $\chi_0(\mathbf Q)$ grow with falling $T$, and the terms $U\chi_0$ of higher order aren't small any more: spin fluctuations, module 14.
:::

:::quiz single
Second-order perturbation theory for the electron gas gives infinity. What does this tell?
- [ ] The electron gas doesn't exist
- [x] An infinite class of diagrams must be summed: the medium screens the force
- [ ] The computer made an error
- [ ] Third order will repair it
> Each order diverges at small $q$, the third worse than the second. The sum of all ring diagrams is finite.
:::

## This module on one page

- $\Sigma=-U^2GGG$, a product in $(\mathbf r,\tau)$.
- Intermediate states: two particles, one hole.
- $-\Im\Sigma=\frac\pi2U^2\rho^3[\omega^2+(\pi T)^2]$.
- Exact for the half-filled atom, and for the dimer at $T=0$, with $G_0$.
- Diverges for the Coulomb gas: screen first.

| Common mistake | Better |
|---|---|
| $G(-\tau)=G(\tau)$ | $G(-\tau)=-G(\beta-\tau)$ |
| Using $G_0$ far from half filling with a wrong $\mu$ | Shift $\mu_0$ so that densities agree |

## Challenge questions

**1.** Estimate the lifetime of an electron 0.1 eV above the Fermi level of a simple metal with $E_F=5$ eV.

:::answer
With screened interactions $U\rho\sim1$ and $\rho\sim\frac1{E_F}$: $-\Im\Sigma\sim\frac{\omega^2}{E_F}=2$ meV. So $\tau=\hbar/2|\Im\Sigma|\approx\frac{0.66\text{ eV fs}}{0.004\text{ eV}}\approx160$ fs, in the range seen by two-photon photoemission.
:::

**2.** Why is the exponent 2 replaced by 1 near a perfectly nested Fermi surface?

:::answer
For a nested surface particle–hole pairs with momentum $\mathbf Q$ exist at every energy with constant density: $\Im\chi_0(\mathbf Q,\nu)\sim\tanh(\nu/4T)$ instead of $\nu/v_Fq$. One integration loses its factor of energy, so $\Im\Sigma\sim\omega$ (or $T$). This is the origin of "marginal" behaviour in weak-coupling theories.
:::

## Plan your project: second order in action

(a) Dimer at half filling and finite temperature: compare $\Sigma(\ii\omega_n)$ from bare and self-consistent second order with the exact one, for $U=2$ and $U=6$. (b) Square lattice, 32 × 32, $U=4$, half filling, $T=0.5$ and $0.2$: compute $\Sigma(\mathbf k,\ii\omega_n)$ at the node $(\pi/2,\pi/2)$ and the antinode $(\pi,0)$, and an estimate of $Z$.

**Plan before you code.** Both parts use the same FFT code. The dimer is a "lattice" with two $k$ points, $\xi=\mp1$ (a hopping of $-\frac12$ on each of two bonds).

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

def second_order(xi, U, beta, N=256, M=1024, loops=1):
    """xi: array of k-space energies measured from mu (any dimension). Returns Sigma(k, iw_n), half filling."""
    ax = tuple(range(xi.ndim)); wn = mb.matsubara(beta, N)
    tau = np.linspace(0, beta, M + 1)
    g0t = -np.exp(-xi[..., None] * tau) * (1 - mb.fermi(xi, beta))[..., None]       # G0(k, tau), exact
    S = np.zeros(xi.shape + (N,), complex)
    iw = 1j * wn
    E = np.exp(-1j * np.outer(wn, tau))
    for _ in range(loops):
        dG = 1 / (iw - xi[..., None] - S) - 1 / (iw - xi[..., None])                 # only the change is summed numerically
        gt = g0t + 2 / beta * (dG @ E).real
        gr = np.fft.ifftn(gt, axes=ax).real
        sr = U**2 * gr**2 * gr[..., ::-1]                                             # Sigma(r, tau)
        st = np.fft.fftn(sr, axes=ax).real
        # exact transform of the linear interpolation
        h = beta / M; x = 1j * wn * h
        a0 = (np.exp(x) - 1 - x) / x**2 * h; b0 = (np.exp(-x) - 1 + x) / x**2 * h
        P = np.exp(1j * np.outer(tau, wn))
        inner = (st[..., 1:-1] @ P[1:-1]) * (a0 + b0)
        new = inner + st[..., :1] * a0 + st[..., -1:] * P[-1] * b0
        S = new if loops == 1 else 0.5 * S + 0.5 * new
    return wn, S

beta = 4.0
xi = np.array([-1.0, 1.0])
print("Hubbard dimer, T = 0.25: Im Sigma of the bonding orbital at the first two Matsubara frequencies")
print("  U      exact               bare second order    self-consistent")
for U in (2.0, 6.0):
    wn, a = second_order(xi, U, beta)
    _, b = second_order(xi, U, beta, loops=60)
    ex = mb.dimer_sigma(1j * wn[:2], U, 1.0, beta, U / 2, True, False)
    f = lambda v: f"{v[0].imag:8.4f} {v[1].imag:8.4f}"
    print(f"{U:4.0f}   {f(ex)}   {f(a[0])}   {f(b[0])}")

L = 32; k = 2 * np.pi * np.arange(L) / L
xi = -2 * (np.cos(k)[:, None] + np.cos(k))
print("\nsquare lattice, U = 4, half filling: Im Sigma(k, i w_n)")
print("   T     k            n=0       n=1       n=2     Z estimate")
for T in (0.5, 0.2):
    wn, S = second_order(xi, 4.0, 1 / T)
    for name, i, j in (("node", 8, 8), ("antinode", 16, 0)):
        s = S[i, j].imag
        print(f"{T:5.1f}   {name:9s} {s[0]:8.4f}  {s[1]:8.4f}  {s[2]:8.4f}    {1/(1-s[0]/wn[0]):.3f}")
```

The program prints:

```text
Hubbard dimer, T = 0.25: Im Sigma of the bonding orbital at the first two Matsubara frequencies
  U      exact               bare second order    self-consistent
   2    -0.1248  -0.1717    -0.1031  -0.1724    -0.0668  -0.1300
   6    -1.9829  -2.0830    -0.9277  -1.5516    -0.2167  -0.5365

square lattice, U = 4, half filling: Im Sigma(k, i w_n)
   T     k            n=0       n=1       n=2     Z estimate
  0.5   node       -0.5069   -0.4734   -0.3802    0.756
  0.5   antinode   -0.5339   -0.4710   -0.3786    0.746
  0.2   node       -0.2973   -0.4346   -0.4663    0.679
  0.2   antinode   -0.3552   -0.4536   -0.4701    0.639
```

**Line by line.**

- The bare $G_0(\mathbf k,\tau)$ is known exactly, so only the small change `dG` is summed over frequencies. That avoids any trouble with tails.
- `ifftn` and `fftn` replace momentum convolutions.
- For the dimer at $U=2$ bare second order is within 20 % at the lowest frequency and nearly exact at the next. It isn't fully exact here, because at this temperature thermally excited states take part.
- At $U=6$ and this temperature the bare version still finds half of the exact value, the self-consistent one only a tenth: self-consistency blurs the pole that makes the gap.
- On the lattice the antinode, a van Hove point, has the larger $|\Im\Sigma|$ and the smaller $Z$. The difference between node and antinode grows on cooling: the seed of the pseudogap.
:::

**Going further.** Continue to the real axis with `mb.pade` and look for deviations from $\omega^2$.

## The research frontier

Second-order self-energies are standard in quantum chemistry (GF2, ADC(2)) for molecules with hundreds of atoms. In real-time simulations second Born is the workhorse for laser-driven solids.

**Read next.** Module 11: many electrons screen the force.

## Sixteen books, one chapter

:::merge
all: In second order the electron creates a particle–hole pair, which gives a lifetime with an ω² law.
mattuck 10:10.1; 11:10.2 | proves with pictures that the quasiparticle at the Fermi surface has infinite life.
agd 4:10.2 | derives the lifetime near the Fermi surface.
fetter 4:10.1,10.2; 11:10.1 | works out the dilute hard-sphere gas, with a famous result for the energy.
mahan 6:10.4 | treats the Hubbard model.
bruus 13:10.1; 14:10.5; 15:10.2 | counts phase space in detail.
coleman 6:10.2; 8:10.1 | explains the T² resistivity of metals this way.
stefanucci 7:10.1; 10:10.1; 15:10.5 | defines second Born with exchange and uses it in real time.
martin 9:10.1,10.3; 10:10.3 | uses the dimer to compare bare and self-consistent results.
economou 13:10.4 | has the Hubbard model as one application.
kadanoff 4:10.1,10.2 | is the original treatment of collisions in Σ.
differ: "Second Born" usually means both second-order diagrams with full G; in the Hubbard model only one is left.
:::

**Further reading on this topic**

:::books
bruus | Chapter 15 | Lifetimes and phase space
fetter | Chapter 4 | The dilute gas in detail
:::
