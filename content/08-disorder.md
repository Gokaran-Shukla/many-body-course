---
title: "Impurities and Disorder"
part: Part II · Self-Energies, One by One
focus: ★★★ Core
time: 8 h
summary: The self-energy of random potentials. Averaging and the dashed line; Born and self-consistent Born approximation; lifetime and mean free path; the T-matrix for strong dilute scatterers; coherent potential approximation; which one to use; crossed diagrams and what the average doesn't show; and magnetic and spin–orbit scattering. Project - an alloy in four approximations against exact supercells.
tag: Scenario 2. Average over dirt, and momentum states get a lifetime.
first: 1,2,3,5
---

Real crystals contain foreign atoms, vacancies, and random strain. The potential isn't periodic, and it differs from sample to sample. Averaged over positions, order returns: the mean Green's function is diagonal in momentum again, and disorder has turned into a self-energy.

:::start
plain: Driving through a town with many random traffic lights, you can't predict each stop. You can predict the average delay. Averaging over all towns of this kind gives a smooth law: your speed drops, and the memory of your starting direction fades with distance.
can: calculate lifetimes due to impurities
can: choose between Born, SCBA, T-matrix and CPA
can: compute the density of states of an alloy
words: disorder average, Born approximation, self-consistent Born approximation, T-matrix, coherent potential approximation, mean free path, Anderson localisation, crossed diagram
:::

## 8.1 Averages and dashed lines

| | |
|---|---|
| **Scenario** | static random potential $V(\mathbf r)=\sum_ju(\mathbf r-\mathbf R_j)$, density $n_i$ |
| **Diagram** | dashed lines from the electron to a cross; all lines at one cross hit the *same* impurity |
| **Self-energy** | Born: $n_i\int\lvert u_{\mathbf k-\mathbf k'}\rvert^2G_0(\mathbf k',\omega)$; T-matrix: $n_iT_{\mathbf{kk}}(\omega)$ |
| **Valid** | $k_F\ell\gg1$ |
| **Key fact** | elastic: $\omega$ is the same on all lines, no frequency sum |

Averaging over positions $\mathbf R_j$ gives momentum conservation at each cross. One line per cross is just a constant $n_iu(0)$, absorbed in $\mu$. Two lines give a lifetime.

:::feyn Born, a repeated hit (T-matrix), rainbow (included in SCBA), and a crossed diagram (left out)
g 0 2 2 2
d 0 2 1 0.8
d 2 2 1 0.8
x 1 0.8
t 1 2.6 Born
g 3 2 4.1 2
g 4.1 2 5.2 2
d 3 2 4.1 0.8
d 4.1 2 4.1 0.8
d 5.2 2 4.1 0.8
x 4.1 0.8
t 4.1 2.6 three hits
g 6.2 2 6.9 2
g 6.9 2 8.1 2
g 8.1 2 8.8 2
d 6.2 2 7.5 0.4
d 8.8 2 7.5 0.4
x 7.5 0.4
d 6.9 2 7.5 1.2
d 8.1 2 7.5 1.2
x 7.5 1.2
t 7.5 2.6 rainbow
g 9.8 2 10.7 2
g 10.7 2 11.6 2
g 11.6 2 12.5 2
d 9.8 2 10.7 0.6
d 11.6 2 10.7 0.6
x 10.7 0.6
d 10.7 2 11.6 0.6
d 12.5 2 11.6 0.6
x 11.6 0.6
t 11.15 2.6 crossed
:::

## 8.2 The Born approximation

With a point-like scatterer $u_q=u$:

$$\Im\Sigma^R=-\pi n_iu^2\rho(\omega)\equiv-\frac{\hbar}{2\tau},\qquad\frac1\tau=\frac{2\pi}\hbar n_iu^2\rho_F .$$

Fermi's golden rule. In real space the averaged propagator falls off as $\ee^{-r/2\ell}$ with the **mean free path** $\ell=v_F\tau$. Momentum states are smeared by $1/\ell$.

This is the lifetime of a *momentum state*. The **transport** time weights each event with the angle, $\frac1{\tau_{tr}}=\frac{2\pi}\hbar n_i\int|u|^2(1-\cos\theta)$. The extra $\cos\theta$ is a *vertex correction*, not part of $\Sigma$ (module 25). For smooth, long-range disorder $\tau_{tr}\gg\tau$.

:::widget disorder
:::

:::quiz single
A clean metal has a residual resistance ratio of 100. What does the self-energy at $T\to0$, $\omega=0$ tell?
- [x] Its imaginary part is the impurity scattering rate $\hbar/2\tau$
- [ ] It vanishes
- [ ] It gives the band gap
- [ ] It's the electron–phonon coupling
> Phonons and electron–electron collisions freeze out. Static impurities remain.
:::

## 8.3 Self-consistent Born

Put the full $G$ on the inner line:

$$\Sigma(\omega)=n_iu^2\,G_{\rm loc}(\omega-\Sigma)\equiv\gamma^2\int\frac{\rho(\epsilon)}{\omega-\epsilon-\Sigma(\omega)}\,\dd\epsilon .$$

This sums all rainbow diagrams. It repairs the band edges, where $\rho_0$ changes fast, and is necessary at Dirac points, where $\rho_0(\omega)\to0$ and the plain Born result makes no sense. If the bare band itself is a semicircle, the result is exactly solvable: a semicircle again, with half width $\sqrt{D^2+4\gamma^2}$.

:::exercise SCBA
Write `scba(z, gamma)` for a semicircular band with $D=1$ (`mb.bethe`), by iterating $\Sigma=\gamma^2\,g(z-\Sigma)$ with mixing.

```python starter
import numpy as np, mb

def scba(z, gamma, n=400):
    return gamma**2 * mb.bethe(np.asarray(z, complex))
```

```python solution
import numpy as np, mb

def scba(z, gamma, n=400):
    z = np.asarray(z, complex)
    S = np.zeros_like(z)
    for _ in range(n):
        S = 0.5 * S + 0.5 * gamma**2 * mb.bethe(z - S)
    return S
```

```python tests
import numpy as np, mb
g = 0.4
w = np.linspace(-2, 2, 2001); z = w + 1e-3j
S = scba(z, g)
A = -mb.bethe(z - S).imag / np.pi
W = np.sqrt(1 + 4 * g**2)
check_close(A[1000], 2 / (np.pi * W), "height of the new semicircle", tol=2e-3)
check_close(np.sum(A) * 0.002, 1, "area 1", tol=5e-3)
check(np.all(S.imag <= 1e-12), "causal")
check(A[abs(abs(w) - 1.2).argmin()] > 0.1, "states beyond the old band edge at 1")
```

**Line by line.**

- Mixing old and new halves makes the iteration stable for strong disorder.
- The plain Born result (starter) has no scattering outside the old band, so no states there.
:::

:::quiz single
At the Dirac point of graphene the plain Born approximation gives $\Im\Sigma=0$. The self-consistent one gives
- [x] a small finite value, exponentially small for weak disorder
- [ ] infinity
- [ ] also zero
- [ ] a negative density of states
> Broadening creates states, and these states allow scattering. The equation has a solution with a finite value.
:::

## 8.4 Strong scatterers: the T-matrix

If a single impurity is strong, sum all repeated hits on it (module 2):

$$\Sigma(\omega)=n_iT(\omega)=\frac{n_iu}{1-u\,G_{\rm loc}(\omega)} .$$

Linear in $n_i$: good for *dilute* impurities of any strength. It contains bound and resonant states. In the unitary limit $u\to\infty$, $\Sigma=-n_i/G_{\rm loc}$, and the potential drops out. For attractive $u$ strong enough, an impurity band appears.

:::quiz single
1 % vacancies in graphene, where $\rho(\omega)\sim|\omega|$. Which self-energy is appropriate?
- [ ] Born, since 1 % is a small number
- [ ] Hartree
- [ ] None, vacancies don't matter
- [x] T-matrix, better self-consistent: a vacancy is an infinitely strong scatterer
> A small concentration doesn't make the potential weak. The T-matrix gives resonances near the Dirac point ("midgap states") that Born misses entirely.
:::

## 8.5 Alloys: CPA

At any concentration and strength of on-site disorder the best *local* self-energy is the **coherent potential approximation**. Put one real atom, chosen with probability $c_i$, into an effective medium with the self-energy $\Sigma$, and demand that on average it scatters nothing:

$$\sum_ic_i\,\frac{\epsilon_i-\Sigma}{1-(\epsilon_i-\Sigma)\,G_{\rm loc}}=0\quad\Longleftrightarrow\quad G_{\rm loc}=\sum_i\frac{c_i}{\mathcal G^{-1}-\epsilon_i},\qquad\mathcal G^{-1}=G_{\rm loc}^{-1}+\Sigma .$$

CPA reproduces Born at weak disorder, the T-matrix at low concentration, and the separate atomic levels at strong disorder. It splits the band if $|\epsilon_A-\epsilon_B|$ exceeds about the bandwidth. It's the static ancestor of DMFT (module 21), with the same self-consistency, and in KKR codes the standard for real alloys.

:::exercise The CPA condition
Write `cpa(z, eps, c, n)` by iterating the second form for a semicircular band with $D=1$. Return $\Sigma$.

```python starter
import numpy as np, mb

def cpa(z, eps, c, n=500):
    z = np.asarray(z, complex)
    return np.full_like(z, np.dot(eps, c))
```

```python solution
import numpy as np, mb

def cpa(z, eps, c, n=500):
    z = np.asarray(z, complex)
    S = np.full_like(z, np.dot(eps, c)) - 0.1j
    for _ in range(n):
        G = mb.bethe(z - S)
        cavity = 1 / G + S
        G = sum(ci / (cavity - ei) for ci, ei in zip(c, eps))
        S = 0.5 * S + 0.5 * (cavity - 1 / G)
    return S
```

```python tests
import numpy as np, mb
w = np.linspace(-2.5, 2.5, 501); z = w + 5e-3j
S = cpa(z, [-0.1, 0.1], [0.5, 0.5])
born = 0.01 * mb.bethe(z)
m = abs(w) < 0.8
check(np.max(abs(S - born)[m]) < 2e-3, "weak disorder: Born")
S = cpa(z, [-1.5, 1.5], [0.5, 0.5])
A = -mb.bethe(z - S).imag / np.pi
check(A[250] < 0.02, "strong disorder: the band splits")
check_close(np.sum(A[:250]) * 0.01, 0.5, "half of the states in each part", tol=0.02)
```

**Line by line.**

- `cavity` is the medium seen by the chosen site, with its own self-energy taken out.
- $S$ must start with a small negative imaginary part, or the iteration may choose an unphysical branch.
:::

## 8.6 What the average hides

Diagrams with **crossed** lines are smaller by $1/k_F\ell$, because the momenta on the inner lines can't all sit on the Fermi surface. But a special class, maximally crossed, is singular for the *conductivity*: it's the interference of a path with its time-reversed twin. It leads to weak localisation and, in one and two dimensions or for strong disorder, to **Anderson localisation**.

The average $G$ and its self-energy don't show localisation. The density of states is smooth across the transition. One must look at the average of $|G|^2$, or at the *distribution* of $\Im\Sigma$: in a localised phase the typical value is zero although the mean is not.

:::quiz multi
Which statements are right?
- [x] For magnetic impurities the electron's spin can flip, and beyond Born the Kondo effect appears
- [ ] CPA describes Anderson localisation
- [x] Impurity scattering gives $\Im\Sigma(\omega=0)\ne0$ at $T=0$, in contrast to electron–electron scattering
- [x] CPA becomes exact for infinitely many neighbours
> CPA is a mean-field theory, with no interference between different sites. Static impurities scatter elastically, and all states on the Fermi surface are open as final states even at $T=0$.
:::

## This module on one page

- Average over positions: dashed lines, no frequency transfer.
- Born: $1/\tau=2\pi n_iu^2\rho/\hbar$. SCBA: full $G$ inside.
- T-matrix: dilute, any strength. CPA: any concentration, local disorder.
- Transport time needs vertex corrections. Localisation needs $|G|^2$.

| Situation | Use |
|---|---|
| weak, many | Born or SCBA |
| strong, few | T-matrix |
| alloy | CPA |
| Dirac point, band edge | SCBA or CPA |

## Challenge questions

**1.** Derive the semicircle with half width $\sqrt{D^2+4\gamma^2}$.

:::answer
For the Bethe lattice $g=\frac{1}{\zeta-\frac{D^2}4g}$ with $\zeta=z-\Sigma=z-\gamma^2g$. So $g=\frac1{z-(\gamma^2+D^2/4)g}$: the same equation with $\frac{D'^2}{4}=\frac{D^2}4+\gamma^2$. Random hopping on a tree and random on-site energy add like variances.
:::

**2.** Resistivity saturates when $\ell$ approaches the lattice spacing. Which part of the theory fails there?

:::answer
The expansion parameter $1/k_F\ell$ is of order one. Crossed diagrams are as large as rainbow ones, and a semiclassical picture of free flight between collisions makes no sense (Ioffe–Regel limit). In CPA $\Im\Sigma$ becomes of the order of the bandwidth, and spectral functions no longer show bands.
:::

## Plan your project: an alloy, four ways

Take a random alloy A₃₀B₇₀ on the square lattice with $\epsilon_{A,B}=\pm2.5t$ relative to each other shifted by $\delta=5t$. Compute the density of states exactly from many supercells, and with virtual-crystal, Born, T-matrix and CPA. Print the error of each.

**Plan before you code.** Local function for any complex energy: average of $1/(z-\epsilon_k)$ over a $k$ grid. Supercells: 30 × 30 sites, periodic, 12 samples, the same broadening $\eta$ for all.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
rng = np.random.default_rng(3)

c, eA, eB, eta = 0.3, 3.5, -1.5, 0.15                   # mean energy 0.3*3.5 - 0.7*1.5 = 0
k = 2 * np.pi * (np.arange(120) + 0.5) / 120
ek = -2 * (np.cos(k)[:, None] + np.cos(k)[None]).ravel()
h, edges = np.histogram(ek, bins=801, range=(-4.01, 4.01))
x, rho0 = (edges[1:] + edges[:-1]) / 2, h / h.sum()     # density of states as a histogram
loc = lambda zeta: (rho0 / (zeta[:, None] - x)).sum(1)  # local Green's function

w = np.arange(-7, 8, 0.05); z = w + 1j * eta
# exact: average over supercells
L, A_ex = 30, np.zeros(len(w))
idx = np.arange(L * L).reshape(L, L)
T = np.zeros((L * L, L * L))
for ax in (0, 1):
    T[idx, np.roll(idx, 1, ax)] = T[np.roll(idx, 1, ax), idx] = -1
ns = 12
for _ in range(ns):
    on = np.full(L * L, eB); on[rng.permutation(L * L)[: int(c * L * L)]] = eA
    e = np.linalg.eigvalsh(T + np.diag(on))
    A_ex += (eta / np.pi / ((w[:, None] - e) ** 2 + eta**2)).mean(1) / ns

dos = lambda S: -loc(z - S).imag / np.pi
var = c * (1 - c) * (eA - eB) ** 2                      # variance of the on-site energy
S_born = var * loc(z)
u = eA - eB                                             # A atoms as impurities in pure B
S_T = eB + c * u / (1 - u * loc(z - eB))
S = np.zeros_like(z) - 0.5j
for _ in range(300):
    G = loc(z - S); cav = 1 / G + S
    G = c / (cav - eA) + (1 - c) / (cav - eB)
    S = 0.4 * S + 0.6 * (cav - 1 / G)
print("method            mean abs. error   weight above w = 2   worst Im Sigma")
hi = w > 2
for name, s in (("virtual crystal", 0 * z), ("Born", S_born), ("T-matrix", S_T), ("CPA", S)):
    A = dos(s)
    print(f"{name:16s}  {np.mean(abs(A - A_ex)):.4f}            {A[hi].sum()*0.05:.3f}               {s.imag.max():+.1e}")
print(f"{'exact':16s}                    {A_ex[hi].sum()*0.05:.3f}")
i = [np.argmin(abs(w - v)) for v in (-4, -2, 0, 1, 2, 3.5, 5)]
print("\n   w      exact    CPA")
for j in i:
    print(f"{w[j]:5.1f}   {A_ex[j]:.4f}   {dos(S)[j]:.4f}")
```

The program prints:

```text
method            mean abs. error   weight above w = 2   worst Im Sigma
virtual crystal   0.0379            0.188               +0.0e+00
Born              0.0226            0.314               -1.6e-02
T-matrix          0.0239            0.225               -1.5e-02
CPA               0.0040            0.293               -1.3e-02
exact                               0.287

   w      exact    CPA
 -4.0   0.0818   0.0827
 -2.0   0.1394   0.1378
 -0.0   0.1064   0.1040
  1.0   0.0644   0.0671
  2.0   0.0334   0.0234
  3.5   0.0553   0.0879
  5.0   0.0697   0.0704
```

**Line by line.**

- `loc` works for any self-energy that depends only on frequency: just shift the argument.
- *Virtual crystal* replaces the alloy by an average atom and shows an undisturbed square-lattice band: wrong everywhere.
- *Born* uses only the variance of the potential. It broadens, but it can't form the separate A-like band.
- The *T-matrix* treats A atoms exactly, one by one. At 30 % they already see each other, and it does no better than Born.
- *CPA* comes closest by a clear margin, with the correct weight in the upper part. The remaining difference is structure from clusters (pairs of A atoms and so on), which a single-site theory can't have.
:::

**Going further.** Add the typical density of states, $\exp\langle\ln\rho_i\rangle$, and watch it drop where states localise.

## The research frontier

First-principles alloy theory (KKR-CPA) predicts high-entropy alloys. Cluster and "typical medium" extensions bring in short-range order and localisation. Twisted 2D materials have a new kind of smooth disorder in the twist angle.

**Read next.** Module 9: the simplest effect of the other electrons.

## Sixteen books, one chapter

:::merge
all: Averaging over impurities gives momentum states a lifetime, with a diagram technique of dashed lines.
agd 3:8.1,8.2,8.6 | the "cross technique" as physicists still use it goes back to these authors.
mahan 4:8.4 | has exact statements for a single scatterer.
bruus 12:8.1; 16:8.2,8.3,8.6 | explains the average with great care and gives weak localisation as an extra.
mattuck 3:8.1,8.2 | sums impurity diagrams as a first example.
economou 6:8.4; 7:8.3,8.5,8.6; 9:8.6 | is the main source for CPA and localisation.
coleman 7:8.1; 10:8.2 | combines disorder and transport.
altland 5:8.6 | derives diffusion and localisation from a field theory of disorder.
martin 16:8.5 | presents CPA as a forerunner of DMFT.
differ: τ for amplitude or probability: Im Σ = −1/2τ here and in most books, but some define it as −1/τ.
:::

**Further reading on this topic**

:::books
economou | Chapters 7 and 9 | Disorder on lattices and localisation
bruus | Chapter 16 | Diagrams for conductivity
:::
