---
title: "Polarons and Cumulants"
part: Part III · Electrons and Bosons
focus: ★★ Important
time: 7 h
summary: One electron and many bosons. The independent-boson model solved exactly; satellites and the Franck–Condon picture; the cumulant expansion; its use for plasmon satellites on top of GW; Fröhlich's large polaron; Holstein's small polaron; continued fractions and the momentum average; and the crossover from light to self-trapped. Project - the Holstein polaron in five approximations.
tag: Scenario 9. No Fermi sea protects this electron. It may be dressed by many bosons at once.
first: 1,2,3,5
---

In a metal Migdal's theorem lets us stop after one phonon. A single electron in an insulator, or a core hole shaking up plasmons, can have many bosons around it. One needs methods that contain many-boson states, and exact models to check them.

:::start
plain: A heavy person sits on a soft sofa and sinks deep. To get up and move over one seat, the whole hollow must form again there. If the hollow is deep, the person hardly moves. That's a self-trapped electron: a small polaron.
can: solve the independent-boson model
can: use a cumulant to get satellites right
can: tell a large polaron from a small one
words: polaron, independent boson model, Huang–Rhys factor, zero-phonon line, cumulant expansion, Fröhlich coupling, Holstein model, self-trapping, momentum average approximation
:::

## 17.1 An exactly solved case

One level, one oscillator: $H=\epsilon c^\dagger c+\Omega b^\dagger b+g\,c^\dagger c\,(b+b^\dagger)$. If the electron is present, the oscillator is just *shifted*. Completing the square (Lang and Firsov) gives $\epsilon\to\epsilon-S\Omega$ with the **Huang–Rhys factor** $S=g^2/\Omega^2$, and at $T=0$ for an electron added to the empty level

$$A(\omega)=\ee^{-S}\sum_{n=0}^\infty\frac{S^n}{n!}\,\delta(\omega-\epsilon+S\Omega-n\Omega).$$

A Poisson distribution of satellites. The first, the **zero-phonon line**, has weight $Z=\ee^{-S}$. The centre of gravity stays at $\epsilon$ (Franck–Condon: the electron jumps, the lattice follows later).

:::exercise Exact self-energy as a continued fraction
The exact Green's function of this model is $G(\omega)=\cfrac{1}{\omega-\epsilon-\cfrac{g^2}{\omega-\epsilon-\Omega-\cfrac{2g^2}{\omega-\epsilon-2\Omega-\cdots}}}$. Write `g_cf(z, g, Om, n)` ($\epsilon=0$) and compare with the Poisson sum. Then write `g_scba` where all factors $1,2,3,\dots$ are replaced by 1.

```python starter
import numpy as np

def g_cf(z, g, Om, n=60):
    return 1 / (z - g**2 / (z - Om))

def g_scba(z, g, Om, n=60):
    return 1 / (z - g**2 / (z - Om))
```

```python solution
import numpy as np

def fraction(z, g, Om, n, rainbow):
    s = 0
    for m in range(n, 0, -1):
        s = (1 if rainbow else m) * g**2 / (z - m * Om - s)
    return 1 / (z - s)

def g_cf(z, g, Om, n=60):
    return fraction(z, g, Om, n, False)

def g_scba(z, g, Om, n=60):
    return fraction(z, g, Om, n, True)
```

```python tests
import numpy as np
from math import factorial, exp
z, g, Om = 0.3 + 0.2j, 1.5, 1.0
S = (g / Om) ** 2
poisson = sum(exp(-S) * S**n / factorial(n) / (z + S * Om - n * Om) for n in range(60))
check_close(g_cf(z, g, Om), poisson, "continued fraction = Poisson", tol=1e-9)
check(abs(g_scba(z, g, Om) - poisson) > 0.05, "SCBA is different at strong coupling")
check_close(g_scba(z, 0.05, Om), g_cf(z, 0.05, Om), "but the same at weak coupling", tol=1e-4)
```

**Line by line.**

- With $n$ bosons present, $n$ of them can be absorbed next: the factor $n$. In diagrams: crossed phonon lines.
- SCBA (rainbow only) forgets them. Its satellites and ground-state energy are wrong at strong coupling.
:::

:::quiz single
A molecule's photoemission shows vibrational peaks of heights 0.37, 0.37, 0.18, 0.06. The Huang–Rhys factor is
- [ ] 0.37
- [ ] 0.5
- [x] 1
- [ ] 2
> The ratio of the second to the first peak is $S$. Here $\ee^{-1}=0.37$.
:::

## 17.2 The cumulant

Write $G(t)=G_0(t)\,\ee^{C(t)}$ and determine $C$ from the lowest-order self-energy:

$$C(t)=\int\frac{\beta(\omega)}{\omega^2}\left(\ee^{-\ii\omega t}+\ii\omega t-1\right)\dd\omega,\qquad\beta(\omega)=-\frac1\pi\Im\Sigma(\epsilon+\omega).$$

The three terms make satellites, an energy shift, and the loss of weight. For the independent boson model this is **exact**: exponentiating the first diagram generates all crossed ones.

For plasmons the same with $\Im\Sigma^{GW}$: **GW + cumulant** reproduces the series of plasmon satellites in the photoemission of sodium, aluminium and silicon at multiples of $\omega_p$, where GW alone puts one at the wrong place. The Dyson equation is the worse way to use a good $\Sigma$ here.

:::widget polaron
:::

:::exercise The cumulant on a grid
For $\beta(\omega)=g^2\delta(\omega-\Omega)$ write `cumulant_dos(w, g, Om, eta)` that builds $G(t)=-\ii\,\ee^{C(t)-\eta t}$ on a time grid and Fourier transforms it.

```python starter
import numpy as np

def cumulant_dos(w, g, Om, eta=0.05):
    t = np.arange(0, 200, 0.02)
    C = -(g / Om) ** 2 * np.ones_like(t)
    G = -1j * np.exp(C - eta * t)
    return np.array([-(np.sum(G * np.exp(1j * x * t)) - G[0] / 2).imag * 0.02 / np.pi for x in w])
```

```python solution
import numpy as np

def cumulant_dos(w, g, Om, eta=0.05):
    t = np.arange(0, 200, 0.02)
    C = (g / Om) ** 2 * (np.exp(-1j * Om * t) + 1j * Om * t - 1)
    G = -1j * np.exp(C - eta * t)
    return np.array([-(np.sum(G * np.exp(1j * x * t)) - G[0] / 2).imag * 0.02 / np.pi for x in w])
```

```python tests
import numpy as np
from math import factorial, exp
w = np.array([-1.0, 0.0, 1.0, 2.0])                     # S = 1: lines at -1, 0, 1, 2
A = cumulant_dos(w, 1.0, 1.0)
exact = [sum(exp(-1) / factorial(n) * 0.05 / np.pi / ((x + 1 - n) ** 2 + 0.0025) for n in range(20)) for x in w]
check_close(A, exact, "Poisson series of satellites", tol=0.01)
```

**Line by line.**

- Expand $\ee^{S\ee^{-\ii\Omega t}}$ in a power series: each term is one satellite.
- $\ii\Omega St$ is the relaxation shift $-S\Omega$. The starter has only the loss of weight.
- `G[0]/2` is the trapezoid correction at $t=0$.
:::

## 17.3 Large polarons

In polar crystals the electron couples to optical phonons with $g_q\propto\frac1q$. Fröhlich's dimensionless $\alpha$: 0.07 in GaAs, about 2 to 4 in halides and SrTiO₃. In lowest order

$$E=-\alpha\hbar\Omega,\qquad\frac{m^*}{m}\approx\frac{1}{1-\alpha/6},\qquad\langle N_{ph}\rangle=\frac\alpha2 .$$

Valid to $\alpha\sim3$. Feynman's path-integral variational method (1955) is good at every $\alpha$. The self-energy to lowest order is $\Sigma_k(\omega)=\sum_q\frac{|g_q|^2}{\omega-\Omega-\epsilon_{k+q}}$, the first term of module 16 with $f=b=0$.

## 17.4 Small polarons

Holstein's model has local coupling: electron on a lattice, an oscillator $\Omega$ on each site. Coupling $\lambda=\frac{g^2}{\Omega\cdot2dt}$ compares the lattice energy with the kinetic energy. For $\lambda\gtrsim1$ and slow phonons the electron becomes heavy with $t_{\rm eff}\approx t\,\ee^{-S}$. The change is fast but **smooth**: a theorem forbids a jump for such coupling.

A good and cheap approximation: the **momentum average** (Berciu). Replace every inner $G_0(\mathbf k,\omega-n\Omega)$ by its average over momentum $\bar g_0(\omega-n\Omega)$. Then *all* diagrams, crossed ones too, sum to a continued fraction:

$$\Sigma(\omega)=\cfrac{g^2\bar g_0(\omega-\Omega)}{1-\cfrac{2g^2\bar g_0(\omega-\Omega)\bar g_0(\omega-2\Omega)}{1-\cdots}} .$$

Exact for $g\to0$ and for $t\to0$.

:::quiz multi
Signs of a small polaron in experiment:
- [x] Broad photoemission peaks whose maximum lies far from the Fermi level
- [ ] Sharp cyclotron resonance with a light mass
- [x] Broad optical absorption at energies of a few times the hopping barrier
- [x] Mobility that *rises* with temperature like $\ee^{-E_a/k_BT}$
> At high temperature the electron hops with thermal help. The broad peak is the Poisson envelope, while the coherent peak with weight $\ee^{-S}$ is invisible.
:::

:::quiz single
Photoemission from a core level of a metal shows a main line and plasmon satellites with weights 1 : 0.5 : 0.125. What is $S$?
- [ ] 0.25
- [x] 0.5
- [ ] 1
- [ ] 2
> Poisson: $1:S:\frac{S^2}2$ with $S=0.5$ gives $1:0.5:0.125$. The main line carries $\ee^{-0.5}=61$ % of the weight.
:::

:::quiz single
What distinguishes the Holstein polaron at strong coupling from a localised electron?
- [ ] It has no energy
- [x] It still moves as a band, with an exponentially large mass
- [ ] Nothing
- [ ] It has no phonons
> Translation symmetry is intact, so its states have definite momentum. Any disorder localises it easily.
:::

## This module on one page

- One level + oscillator: Poisson satellites, $Z=\ee^{-S}$, shift $-S\Omega$, centre unchanged.
- Cumulant: $G=G_0\ee^{C}$ from the first diagram; exact here, good for plasmon satellites.
- Fröhlich: $E=-\alpha\Omega$, $m^*=m/(1-\alpha/6)$.
- Holstein: smooth crossover to a heavy small polaron.
- Momentum average: all diagrams, approximately.

| Common mistake | Better |
|---|---|
| Migdal theory for one electron | No Fermi sea, no small parameter |
| Peak position = ground state | The maximum is at $\epsilon$, the ground state at $\epsilon-S\Omega$ |

## Challenge questions

**1.** Show that the first moment of $A(\omega)$ in the Poisson series is $\epsilon$.

:::answer
$\langle n\rangle=S$ for a Poisson distribution, so $\langle\omega\rangle=\epsilon-S\Omega+S\Omega=\epsilon$. In general the first moment is $\bra0c[H,c^\dagger]\ket0=\epsilon$ since the mean displacement vanishes before the electron arrives.
:::

**2.** Why does a cumulant built on $G_0$ fail near a Fermi level?

:::answer
It treats only the *addition* (or only the removal) of a particle, with no recoil. Near $E_F$ particle and hole parts mix: a satellite of the hole spectrum may lie above $E_F$. The retarded cumulant with both parts improves it. Recoil, the change of electron energy when it gives momentum to the boson, is treated only on average.
:::

## Plan your project: the Holstein polaron

One dimension, $t=1$, $\Omega=1$. Compute the ground-state energy for several $\lambda=g^2/2\Omega t$ in second order, SCBA, momentum average, atomic limit, and numerically exactly with the variational basis of Bonča, Trugman and Batistić. Known: $E=-2.46968$ for $g=1$, i.e. $\lambda=0.5$.

**Plan before you code.** Basis: positions relative to the electron. Start with no phonon and apply hopping and phonon creation $N_h$ times. At total momentum 0 all phases are 1.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

def exact(g, Om=1.0, Nh=11):
    """Ground state at K = 0. A state is a tuple of (site relative to the electron, number of phonons)."""
    start = (); index = {start: 0}; states = [start]; new = [start]
    def shift(s, d): return tuple(sorted((x - d, n) for x, n in s))
    def add(s, d):
        q = dict(s); q[0] = q.get(0, 0) + d
        return tuple(sorted((x, n) for x, n in q.items() if n > 0))
    for _ in range(Nh):
        nxt = []
        for s in new:
            for r in (shift(s, 1), shift(s, -1), add(s, 1)):
                if r not in index:
                    index[r] = len(states); states.append(r); nxt.append(r)
        new = nxt
    r, c, v = [], [], []
    for k, s in enumerate(states):
        n0 = dict(s).get(0, 0)
        r.append(k); c.append(k); v.append(Om * sum(n for _, n in s))
        for q in (shift(s, 1), shift(s, -1)):
            if q in index: r.append(index[q]); c.append(k); v.append(-1.0)
        q = add(s, 1)
        if q in index:
            r += [index[q], k]; c += [k, index[q]]; v += [g * np.sqrt(n0 + 1)] * 2
    H = sp.csr_matrix((v, (r, c)), shape=(len(states),) * 2)
    e, x = eigsh(H, k=1, which="SA")
    return e[0], x[0, 0] ** 2, len(states)

gbar = lambda w: -1 / np.sqrt(w * w - 4)                      # local G0 of the chain, below the band

def solve(sigma):                                             # lowest E with E = -2 + Sigma(E)
    grid = np.linspace(-12.0, -2.0 - 1e-6, 20001)             # scan upwards: the first crossing is the ground state
    hi = next(x for x in grid if x > -2 + sigma(x)); lo = hi - 1e-3
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if m < -2 + sigma(m) else (lo, m)
    return lo

def ma(g, Om, rainbow, nmax=60):
    def s(E):
        x = 0.0
        for n in range(nmax, 0, -1):
            x = (1 if rainbow else n) * g * g / (1 / gbar(E - n * Om) - x)
        return x
    return s

print("lambda   2nd order    SCBA     momentum avg.   atomic limit    exact      Z(exact)")
for lam in (0.1, 0.5, 1.0, 1.5, 2.0):
    g = np.sqrt(2 * lam)
    e, Z, n = exact(g)
    pt = -2 + g * g * gbar(-3.0)
    print(f"{lam:5.1f}    {pt:8.4f}   {solve(ma(g,1.0,True)):8.4f}     {solve(ma(g,1.0,False)):8.4f}       {-g*g-2*np.exp(-g*g):8.4f}     {e:9.5f}   {Z:.4f}")
print("states in the variational basis:", n)
```

The program prints:

```text
lambda   2nd order    SCBA     momentum avg.   atomic limit    exact      Z(exact)
  0.1     -2.0894    -2.0871      -2.0894        -1.8375      -2.09026   0.9466
  0.5     -2.4472    -2.4026      -2.4532        -1.7358      -2.46968   0.7384
  1.0     -2.8944    -2.7511      -2.9550        -2.2707      -2.99883   0.4893
  1.5     -3.3416    -3.0682      -3.5678        -3.0996      -3.62225   0.2597
  2.0     -3.7889    -3.3632      -4.3412        -4.0366      -4.37788   0.0967
states in the variational basis: 5063
```

**Line by line.**

- `shift` moves the electron: seen from it, all phonons move the other way. `add` creates a phonon under the electron.
- The basis covers the infinite lattice, with no finite-size error. It converges very fast in the number of generations and reproduces the published value for $\lambda=0.5$ to all digits shown.
- Second order is fine at $\lambda=0.1$ and too weak later. SCBA, with rainbow diagrams only, is hardly better.
- The momentum average is within a few per cent at every coupling: crossed diagrams matter more than exact momenta.
- $Z$, the weight of the bare electron in the polaron, falls quickly with $\lambda$: mass increases as $1/Z$.
- The atomic limit $-g^2-2t\ee^{-S}$ becomes good beyond $\lambda=2$.
:::

**Going further.** Compute the dispersion $E(K)$ by adding phases $\ee^{\pm\ii K}$ to the hops, and get the mass.

## The research frontier

First-principles polaron equations now find the shape and energy of polarons in oxides and halide perovskites from density-functional perturbation theory, including both limits. Diagrammatic Monte Carlo gives exact polaron self-energies for models.

**Read next.** Module 18: two electrons bound by phonons.

## Sixteen books, one chapter

:::merge
all: A single carrier drags a cloud of bosons. For local coupling the problem can be solved exactly.
mahan 4:17.1,17.2; 7:17.3,17.4 | has the independent-boson model in all details and the large and small polaron.
stefanucci 6:17.2; 16:17.1,17.3 | derives satellites and the cumulant from the contour theory.
martin 15:17.2 | shows GW plus cumulant for plasmon satellites, with experiments.
coleman 8:17.1 | uses the coupling to one oscillator as an exercise in Green's functions.
bruus 17:17.3 | treats the polar coupling in the diagram language.
fetter 12:17.3 | mentions the polaron as an application.
altland 4:17.3 | gives Feynman's variational approach as an exercise in path integrals.
economou 7:17.4 | connects self-trapping with localisation.
differ: Definition of g (with or without 1/√N), of λ (factor 2d or bandwidth), and of S.
:::

**Further reading on this topic**

:::books
mahan | Sections on the independent-boson model and polarons | The reference
giustino | Section on polarons | First-principles view
:::
