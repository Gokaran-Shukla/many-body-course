---
title: "One Dimension: No Quasiparticles"
part: Part IV · Strong Correlation
focus: ★★ Important
time: 7 h
summary: Where perturbation theory in Σ breaks down for good. The logarithms of second order; competing Cooper and Peierls channels; linear bands and density waves as the true excitations; bosonisation and the two Luttinger parameters; Green's function with a branch cut instead of a pole; spin–charge separation; tunnelling into wires; and impurities that cut a chain. Project - Luttinger parameters from exact diagonalisation.
tag: Scenario 15. Electrons on a line can't avoid each other. Only collective waves survive.
first: 1,3,4,5
---

In one dimension an electron can't go around another one. Push one and all move. The Fermi surface is just two points, and phase space, which protected quasiparticles in module 10, now works against them. Remarkably, the interacting problem becomes *solvable*, in terms of sound waves.

:::start
plain: On a crowded single-lane road no car moves on its own. What you see from above is waves of density running forward or backward. A single car has lost its identity. The waves are simple.
can: show how second order fails in one dimension
can: use the parameters K and u
can: recognise a Luttinger liquid in data
words: Luttinger liquid, bosonisation, Luttinger parameter, spin–charge separation, anomalous exponent, umklapp scattering, zero-bias anomaly
:::

## 24.1 The failure

With $\epsilon=\pm v(k\mp k_F)$, energy and momentum conservation are the *same* equation for particles moving in one direction. All scattering partners are resonant. Second order gives for $k=k_F$

$$\Re\Sigma(\omega)\sim-g^2\,\omega\ln\frac{D}{|\omega|}\quad\Rightarrow\quad Z^{-1}=1+g^2\ln\frac D{|\omega|}\to\infty .$$

So $Z\to0$ logarithmically: **no quasiparticle**. In addition both the particle–particle bubble at $q=0$ (Cooper) and the particle–hole bubble at $2k_F$ (Peierls) diverge as $\ln\frac DT$, with opposite signs in the self-consistent equations. No single ladder may be summed alone; one needs all parquet diagrams (module 15) or renormalisation (module 31).

| | |
|---|---|
| **Scenario** | wires, nanotubes, chains, edges |
| **Self-energy** | no expansion; $G$ has a branch point $\omega^{\alpha-1}$ |
| **Method** | bosonisation, Bethe ansatz, density-matrix renormalisation |

## 24.2 Density waves

Near $k_F$ a particle–hole pair with small $q$ has energy $vq$, whatever its position: a *sharp* excitation, unlike in higher dimensions. Density operators $\rho_q$ obey boson commutation rules (Tomonaga), and interactions of the form $\rho\rho$ are quadratic in them. So

$$H=\frac{\hbar u}{2\pi}\int\dd x\left[\frac1K(\partial_x\phi)^2+K(\partial_x\theta)^2\right].$$

Everything is in two numbers: the velocity $u$ and the **Luttinger parameter** $K$ ($K=1$ free, $K<1$ repulsive, $K>1$ attractive). For forward scattering $g_2,g_4$: $K=\sqrt{\frac{1+\frac{g_4}{2\pi v}-\frac{g_2}{2\pi v}}{1+\frac{g_4}{2\pi v}+\frac{g_2}{2\pi v}}}$ (spinless).

Thermodynamics gives both: compressibility $\kappa=\frac{K}{\pi u}$ and Drude weight $\mathcal D\propto uK$.

## 24.3 Power laws

$$\langle c^\dagger(x)c(0)\rangle\sim\frac{\sin k_Fx}{x^{1+\gamma}},\qquad n_k-\tfrac12\sim-\mathrm{sgn}(k-k_F)|k-k_F|^{\gamma},\qquad\rho(\omega)\sim|\omega|^{\gamma},\qquad\gamma=\frac{K+K^{-1}}2-1$$

(spinless). The step in $n_k$ disappears: it's continuous with infinite slope. Density of states *vanishes* at the Fermi level: tunnelling into the end or middle of a carbon nanotube shows $G\sim T^\gamma$, $V^\gamma$. Correlations $\langle nn\rangle$ at $2k_F$ decay as $x^{-2K}$, pairing as $x^{-2/K}$: the slower one dominates.

:::widget oned
:::

:::exercise Exponents
Write `exponents(K)` that returns $\gamma$, the exponent of the charge correlation at $2k_F$ ($2K$), of the pairing ($2/K$), and the name of the leading one.

```python starter
def exponents(K):
    return K - 1, 2.0, 2.0, "none"
```

```python solution
def exponents(K):
    g = (K + 1 / K) / 2 - 1
    return g, 2 * K, 2 / K, "charge" if K < 1 else "pairing" if K > 1 else "none"
```

```python tests
check_close(exponents(1.0)[:3], (0, 2, 2), "free fermions")
check_close(exponents(0.5)[0], 0.25, "repulsion")
check_close(exponents(2.0)[0], exponents(0.5)[0], "attraction and repulsion both destroy the step", tol=1e-12)
check(exponents(0.5)[3] == "charge" and exponents(2.0)[3] == "pairing", "who wins")
```

**Line by line.**

- $\gamma$ is symmetric under $K\to1/K$ and *quadratic* in the interaction, as the logarithm of second order suggested: $x^{-\gamma}=1-\gamma\ln x+\dots$
:::

:::quiz single
An STM measures the density of states of a clean wire of interacting electrons and finds it falling to zero as a power law at zero bias. This is due to
- [x] the absence of quasiparticles: adding one electron disturbs all others
- [ ] a band gap
- [ ] bad contact
- [ ] superconductivity
> In a gap the current would be activated, and exponent and temperature scaling tell a power law apart.
:::

## 24.4 Spin and charge separate

With spin there are two sets of waves, with velocities $u_\rho$ and $u_\sigma$. An added electron falls apart into a **holon** (charge) and a **spinon** (spin) that run away from each other. $A(k,\omega)$ has two singularities at $\omega=u_\sigma q$ and $u_\rho q$, no pole. In the Hubbard chain at large $U$: $u_\rho\approx2t\sin k_F$, $u_\sigma\approx\frac{\pi J}2$. Photoemission on SrCuO₂ and tunnelling between parallel wires in GaAs showed both branches.

At half filling **umklapp** scattering ($4k_F=2\pi$) opens a charge gap for any repulsion, while the spin sector stays gapless (module 22).

:::quiz single
A quasi-one-dimensional metal shows a specific heat $\gamma T$ and Pauli susceptibility like a normal metal. Does this rule out a Luttinger liquid?
- [ ] Yes
- [x] No, thermodynamics of a Luttinger liquid looks like that of a Fermi liquid; one must look at one-particle spectra or tunnelling
- [ ] Yes, if $K<1$
- [ ] Only at $T=0$
> Bosons with linear dispersion in one dimension have $C\propto T$ too. The difference is in $G$.
:::

## 24.5 One impurity

For repulsive interaction ($K<1$) even the weakest impurity cuts the chain at $T=0$ (Kane and Fisher): backscattering grows on cooling as $T^{K-1}$ and the conductance of a weak link vanishes as $T^{2/K-2}$. Physically: Friedel oscillations around the impurity scatter electrons coherently. For attraction the impurity heals. A clean wire between Fermi-liquid leads has $G=\frac{e^2}h$ per channel, regardless of $K$.

:::exercise Flow of an impurity
Weak impurity $V$: $\frac{\dd V}{\dd l}=(1-K)V$; weak link $t$: $\frac{\dd t}{\dd l}=(1-\frac1K)t$, with $l=\ln\frac{D}{T}$. Write `flow(K, x0, T, kind)` that returns the coupling at temperature $T$ ($D=1$).

```python starter
import numpy as np

def flow(K, x0, T, kind):
    return x0
```

```python solution
import numpy as np

def flow(K, x0, T, kind):
    a = 1 - K if kind == "impurity" else 1 - 1 / K
    return x0 * T ** (-a)
```

```python tests
check(flow(0.7, 0.01, 1e-4, "impurity") > 0.1, "repulsion: the impurity grows")
check(flow(0.7, 0.01, 1e-4, "link") < 1e-3, "and a link becomes weaker")
check_close(flow(1.0, 0.3, 1e-6, "link"), 0.3, "free electrons: nothing happens")
check_close(flow(0.5, 0.1, 1e-2, "link") ** 2 / flow(0.5, 0.1, 1.0, "link") ** 2, 1e-4, "conductance ~ T^(2/K - 2)", tol=1e-9)
```

**Line by line.**

- $T^{-a}=\ee^{al}$ solves the linear flow.
- Conductance goes with the square of the amplitude: exponent $2(\frac1K-1)$.
:::

:::quiz multi
Which statements about one dimension are right?
- [x] $Z=0$ for any interaction, however weak
- [x] There is still a sharp wave vector $k_F$ given by the density
- [ ] Long-range order appears at low temperature
- [x] GW and DMFT miss the power laws
> Luttinger's theorem holds: singularities stay at $k_F$. Order is destroyed by fluctuations, only power-law correlations remain. GW gives a quasiparticle pole or wrong logarithms.
:::

## This module on one page

- 1D phase space makes $\Sigma$ log-singular: $Z\to0$.
- Bosons: $u$ and $K$. $\gamma=\frac12(K+K^{-1})-1$.
- Spin and charge move separately.
- Umklapp at half filling: Mott gap for any $U$.
- An impurity cuts a repulsive wire.

| Common mistake | Better |
|---|---|
| Fitting a broad ARPES peak with one Lorentzian | Look for two branches or edges |
| $K$ of the model with or without spin | $K_\rho=\frac12$ is the limit $U\to\infty$ of the Hubbard chain |

## Challenge questions

**1.** Derive $K$ from compressibility and velocity for free spinless fermions.

:::answer
$\kappa=\frac{\partial n}{\partial\mu}=\frac{1}{\pi v_F}$ in 1D. With $\kappa=\frac{K}{\pi u}$ and $u=v_F$: $K=1$.
:::

**2.** Why do three-dimensional crossovers appear in real chain compounds?

:::answer
Hopping $t_\perp$ between chains is a relevant perturbation for $\gamma<1$: it grows as $T$ falls and becomes effective at $T^*\sim t_\perp\left(\frac{t_\perp}{t}\right)^{\gamma/(1-\gamma)}$. Below $T^*$ one finds a 3D Fermi liquid or order, above it Luttinger behaviour. A Mott gap can block this.
:::

## Plan your project: K and u from small rings

Spinless fermions with neighbour repulsion $V$ at half filling (the XXZ chain): $H=-t\sum(c^\dagger_ic_{i+1}+h.c.)+V\sum n_in_{i+1}$. From exact energies of rings with 10 to 18 sites extract $K$ and $u$, and compare with the Bethe ansatz: $K=\frac{\pi}{2\arccos(-V/2t)}$, $u=\frac{\pi t\sin\theta}{\theta}$ with $\cos\theta=\frac{V}{2t}$.

**Plan before you code.** $\frac{1}{\kappa}$: $\frac{\pi u}{K}=L\,[E(N+1)+E(N-1)-2E(N)]$. Velocity from the lowest state with momentum $\frac{2\pi}L$: $u=\frac{E_1-E_0}{2\pi/L}$. Choose boundary signs so that the ground state is unique.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

def ham(L, N, V):
    basis = np.array([sum(1 << i for i in c) for c in combinations(range(L), N)])
    index = {int(s): k for k, s in enumerate(basis)}
    bc = 1 if N % 2 else -1                                    # (anti)periodic: closed shell for odd (even) N
    diag = np.zeros(len(basis)); r, c, v = [], [], []
    for i in range(L):
        j = (i + 1) % L
        ni, nj = basis >> i & 1, basis >> j & 1
        diag += V * ni * nj
        k = np.nonzero(ni != nj)[0]
        t = basis[k] ^ (1 << i) ^ (1 << j)
        sign = 1 if j > i else bc * (-1) ** (N - 1)            # crossing the boundary passes N-1 fermions
        r += [index[int(x)] for x in t]; c += list(k); v += [-1.0 * sign] * len(k)
    H = sp.csr_matrix((v, (r, c)), shape=(len(basis),) * 2) + sp.diags(diag)
    return H

def lowest(L, N, V, k=1):
    H = ham(L, N, V)
    e, v = eigsh(H, k=k, which="SA")
    o = np.argsort(e)
    return e[0] if k == 1 else (e[o], v[:, o])

def bethe(V):
    th = np.arccos(V / 2)
    return np.pi / 2 / np.arccos(-V / 2), np.pi * np.sin(th) / th

print(" V/t     L     u (rings)   u (Bethe)     K (rings)   K (Bethe)")
for V in (0.0, 1.0, 1.6, -1.0):
    for L in (10, 14, 18):
        N = L // 2                                             # odd: periodic boundary
        e, v = lowest(L, N, V, k=6)
        g = v[:, 0]
        gap = None
        for a in range(1, 6):                                  # density wave: rho_q |0> with q = 2 pi / L
            basis = np.array([sum(1 << i for i in c) for c in combinations(range(L), N)])
            occ = (basis[:, None] >> np.arange(L)) & 1
            rho = occ @ np.exp(2j * np.pi * np.arange(L) / L)
            if abs(v[:, a] @ (rho * g)) > 0.1:
                gap = e[a] - e[0]; break
        u = gap * L / 2 / np.pi
        d2 = lowest(L, N + 1, V) + lowest(L, N - 1, V) - 2 * e[0]
        K = np.pi * u / (L * d2)
        kb, ub = bethe(V)
        print(f"{V:4.1f}   {L:3d}     {u:7.4f}     {ub:7.4f}       {K:7.4f}     {kb:7.4f}")
```

The program prints:

```text
 V/t     L     u (rings)   u (Bethe)     K (rings)   K (Bethe)
 0.0    10      1.9673      2.0000        0.9755      1.0000
 0.0    14      1.9833      2.0000        0.9875      1.0000
 0.0    18      1.9899      2.0000        0.9924      1.0000
 1.0    10      2.5240      2.5981        0.7290      0.7500
 1.0    14      2.5608      2.5981        0.7397      0.7500
 1.0    18      2.5758      2.5981        0.7440      0.7500
 1.6    10      2.8585      2.9292        0.6290      0.6288
 1.6    14      2.9009      2.9292        0.6340      0.6288
 1.6    18      2.9168      2.9292        0.6349      0.6288
-1.0    10      1.3536      1.2990        1.5413      1.5000
-1.0    14      1.3282      1.2990        1.5228      1.5000
-1.0    18      1.3170      1.2990        1.5142      1.5000
```

**Line by line.**

- `bc` chooses the boundary phase so that the lowest momenta form a closed shell for each particle number.
- To find the right excited state the program looks for the one that is reached by a density wave with $q=\frac{2\pi}{L}$: the first boson.
- For $V=0$: $u=2\sin k_F=2$ and $K=1$ up to lattice corrections, which fall as $1/L^2$.
- For repulsion $u$ rises and $K$ falls. Small rings already agree with the exact solution within a few per cent, best where corrections are regular, and slower near $V=2t$, where the chain becomes an insulator.
- A many-body problem without quasiparticles is described by two numbers from ground-state energies.
:::

**Going further.** Compute $n_k$ and see how the step shrinks with $L$ as $L^{-\gamma}$.

## The research frontier

Cold atoms in tubes test Luttinger theory, spin–charge separation included, with adjustable interactions. Nonlinear Luttinger liquids describe effects of band curvature. Mirror twin boundaries in MoSe₂ and stacking domain walls in twisted layers give new wires.

**Read next.** Part V: from self-energies to measured response.

## Sixteen books, one chapter

:::merge
all: In one dimension the quasiparticle pole is replaced by power laws, and density waves are the elementary excitations.
bruus 19:24.1,24.2,24.3,24.4 | gives a complete introduction to bosonisation with spin.
mahan 4:24.2,24.3 | solves Tomonaga's and Luttinger's models.
altland 3:24.2; 6:24.5; 5:24.2 | derives bosonisation from the field integral and treats the impurity problem.
stefanucci 2:24.2 | works out the Luttinger model in second quantisation.
agd 4:24.1 | states where the theory of the Fermi liquid can't hold.
martin 2:24.4 | shows experiments with spin–charge separation.
economou 7:24.5 | remarks that all states in one dimension are localised by disorder.
fradkin 6:24.1,24.2,24.3,24.4 | is one of the most complete introductions to the Luttinger liquid.
differ: K or 1/K, φ and θ exchanged, and factors of 2 with spin. Check with free fermions, K = 1.
:::

**Further reading on this topic**

:::books
giamarchi | The first five chapters | The standard text
bruus | Chapter 19 | A short first course
:::
