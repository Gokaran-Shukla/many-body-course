---
title: "Ladders and the T-Matrix"
part: Part II · Self-Energies, One by One
focus: ★★ Important
time: 7 h
summary: Repeated scattering of two particles. When bubbles aren't enough; the particle–particle ladder and Galitskii's self-energy; scattering length and effective interaction; two electrons solved exactly on a lattice; pairs, doublons and the Cooper instability; the particle–hole ladder, excitons and magnons; and the Fermi polaron. Project - one impurity spin in a Fermi sea, compared with exact diagonalisation.
tag: Scenario 6. Low density, strong force. Two particles collide again and again before anyone else comes along.
first: 1,2,3,5
---

GW sums bubbles, because the force is long-ranged and many electrons react at once. In a *dilute* system with a *strong short-range* force the opposite holds: a third particle is rarely near. What matters is that two particles that meet may collide many times. These are the ladder diagrams.

:::start
plain: In an almost empty room two people who bump into each other sort it out between themselves. You don't need to know what the others do. You do need the whole encounter, not only the first contact.
can: sum ladders for a short-range force
can: find effective interactions that stay finite for infinite repulsion
can: recognise bound pairs, Cooper pairs and magnons as poles
words: ladder diagram, T-matrix, scattering length, effective interaction, Cooper instability, magnon, Fermi polaron, doublon
:::

## 13.1 The recipe

| | |
|---|---|
| **Scenario** | low density, or few holes; strong short-range force |
| **Diagram** | two lines with many rungs, one closed back |
| **Self-energy** | $\Sigma_\sigma(k)=\frac1\beta\sum_KT(K)\,G_{\bar\sigma}(K-k)$ (times $\ee^{\ii\Omega0^+}$) |
| **Pair function** | $T(K)=\dfrac{U}{1-U\,\phi(K)}$, $\ \phi(\mathbf K,\Omega)=\dfrac1N\sum_{\mathbf p}\dfrac{1-f_{\mathbf p}-f_{\mathbf K-\mathbf p}}{\Omega-\xi_{\mathbf p}-\xi_{\mathbf K-\mathbf p}}$ |
| **Valid** | $k_Fa\ll1$, where $a$ is the scattering length |

:::feyn The T-matrix as a sum of ladders
g 0 0 1 0
g 0 1.4 1 1.4
o 1.5 0.7 0.75 T
g 2 0 3 0
g 2 1.4 3 1.4
t 3.5 0.7 =
g 4 0 5 0
g 4 1.4 5 1.4
w 5 0 5 1.4
g 5 0 6 0
g 5 1.4 6 1.4
t 6.4 0.7 +
g 6.8 0 7.6 0
g 6.8 1.4 7.6 1.4
w 7.6 0 7.6 1.4
g 7.6 0 8.8 0
g 7.6 1.4 8.8 1.4
w 8.8 0 8.8 1.4
g 8.8 0 9.6 0
g 8.8 1.4 9.6 1.4
t 10.1 0.7 + …
:::

Why ladders? Compare two third-order diagrams. Each *hole* line restricts a momentum to the small Fermi sea, a factor of the density. Ladders have only one hole line, however many rungs.

## 13.2 Effective interaction

At low density and energy $T$ becomes a constant. In three dimensions $T_0=\frac{4\pi\hbar^2a}{m}$ with the scattering length $a$. For a hard core $U=\infty$ but $a$ is just the diameter. On the square or cubic lattice

$$U_{\rm eff}=\frac{U}{1+U\,\overline{\phi}},\qquad\overline\phi=\frac1N\sum_{\mathbf p}\frac{1}{2(\epsilon_{\mathbf p}-\epsilon_{\min})},$$

which stays finite for $U\to\infty$: electrons simply avoid each other and pay kinetic energy of the order of the bandwidth. Kanamori used this in 1963 to explain why nickel is a ferromagnet but palladium isn't.

First-order perturbation theory with $U_{\rm eff}$ is *better* than second order with $U$. The exact low-density expansion of the energy (Galitskii, Huang, Yang and Lee) is $\frac{E}{N}=\frac35E_F\left[1+\frac{10}{9\pi}k_Fa+\dots\right]$.

:::widget ladder
:::

:::exercise Two electrons, exactly
Two electrons with opposite spin on a ring of $N$ sites with total momentum 0. The T-matrix has a pole at the exact energies: $1=\frac UN\sum_p\frac{1}{E-2\epsilon_p}$. Write `ground2(N, U)` that finds the lowest root for $U>0$.

```python starter
import numpy as np

def ground2(N, U):
    e = -2 * np.cos(2 * np.pi * np.arange(N) / N)
    return 2 * e.min() + U / N
```

```python solution
import numpy as np

def ground2(N, U):
    e = np.sort(np.round(-4 * np.cos(2 * np.pi * np.arange(N) / N), 12))
    levels = np.unique(e)
    lo, hi = levels[0] + 1e-12, levels[1] - 1e-12       # the root lies between the first two free levels
    f = lambda E: U / N * np.sum(1 / (E - e)) - 1       # falls from +inf to -inf
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) > 0 else (lo, m)
    return lo
```

```python tests
import numpy as np, mb
for N, U in ((3, 2.0), (4, 5.0)):
    h = np.zeros((N, N))
    for i in range(N): h[i, (i + 1) % N] = h[(i + 1) % N, i] = -1
    H, c = mb.hubbard(h, U, 0.0)
    n = np.array([bin(i).count("1") for i in range(4**N)])
    up = np.diag(sum(c[i].T @ c[i] for i in range(N)))
    s = np.where((n == 2) & (abs(up - 1) < 1e-9))[0]
    e = np.linalg.eigvalsh(H[np.ix_(s, s)])
    check(np.min(abs(e - ground2(N, U))) < 1e-8, f"ring of {N}, U = {U}: an exact eigenvalue")
check(ground2(20, 1e6) - (-4) < 0.2, "infinite repulsion costs only a finite energy")
```

**Line by line.**

- For two particles in an empty lattice there are no other electrons. The ladder is *all* diagrams, so the pole is exact.
- Every root lies between two free levels: repulsion can push a level only up to the next one.
- First-order theory (starter) grows with $U$ without limit.
:::

:::quiz single
Electrons repel each other with $U\to\infty$ on a nearly empty lattice. The self-energy
- [ ] vanishes
- [x] stays finite, of the order of bandwidth times density
- [ ] becomes negative
- [ ] is infinite too
> Two electrons simply avoid sharing a site. The wave function gets a node, which costs only kinetic energy.
:::

## 13.3 Attraction: pairs

For $U<0$ the equation $1=U\phi$ has a solution *below* the free pairs: a **bound pair**. In an empty three-dimensional lattice this needs a minimum strength. With a filled Fermi sea the factor $1-2f$ restricts $\mathbf p$ to states above $E_F$ and holes below, where the density of states is finite:

$$\phi(0,\Omega\to0)\approx-\rho_F\ln\frac{\omega_c}{T}\quad\Rightarrow\quad T_c\sim\omega_c\,\ee^{-1/\rho_F|U|}.$$

Any attraction gives a pole: the **Cooper instability**, a disease of the normal state that is cured by superconductivity (module 18). Between the two limits lies the crossover from BCS pairs to a Bose condensate of molecules, studied with cold atoms.

Curiously, *repulsive* $U$ on a lattice also has a bound state, **above** the band: two electrons on a site can't break up, because no free states with energy $U$ exist. Cold-atom experiments see such *doublons* live long.

:::quiz single
Which feature of a Fermi sea makes any weak attraction sufficient for pairing?
- [ ] Its high energy
- [ ] The lattice
- [x] The constant density of pair states down to zero energy, which gives a logarithm
- [ ] The Coulomb repulsion
> In three dimensions the density of pair states of an empty space vanishes like $\sqrt E$ and the integral converges. The sea blocks the lowest states and leaves a constant density. That turns three dimensions effectively into two.
:::

## 13.4 Particle–hole ladders

Turn one line around: an electron and a hole interact repeatedly. With $\bar\chi=\frac{\chi_0^{\up\dn}}{1-U\chi_0^{\up\dn}}$ one gets, in a ferromagnet, a pole at low energy: the **magnon**, a bound state of a spin-down electron and a spin-up hole with $\omega_q=Dq^2$. That it starts at zero energy follows from Goldstone's theorem and holds in this approximation only if the mean-field $\Sigma$ of the electrons belongs to the same set of diagrams. In insulators the same ladders with $W$ give **excitons** (module 15).

A hole that emits and absorbs magnons has a self-energy like that from phonons. In a half-metal this gives states *inside* the gap (non-quasiparticle states).

:::exercise Goldstone in numbers
For a ferromagnet with one electron per site on a ring with $N$ sites, all spins up: $\epsilon^\up_k=\epsilon_k$, $\epsilon^\dn_k=\epsilon_k+U$. Magnon: $1=\frac UN\sum_k\frac{1}{\epsilon^\dn_{k+q}-\epsilon^\up_k-\omega}$. Write `magnon(q_index, N, U)` for the lowest root by bisection below the continuum.

```python starter
import numpy as np

def magnon(m, N, U):
    return 4 / U * (1 - np.cos(2 * np.pi * m / N))
```

```python solution
import numpy as np

def magnon(m, N, U):
    k = 2 * np.pi * np.arange(N) / N
    d = -2 * np.cos(k + 2 * np.pi * m / N) + 2 * np.cos(k) + U
    f = lambda w: U * np.mean(1 / (d - w)) - 1            # rises with w
    lo, hi = -U, d.min() - 1e-9
    for _ in range(100):
        x = (lo + hi) / 2
        lo, hi = (lo, x) if f(x) > 0 else (x, hi)
    return lo
```

```python tests
import numpy as np
check_close(magnon(0, 24, 10.0), 0.0, "q = 0 costs nothing", tol=1e-9)
check(magnon(1, 24, 10.0) < 0, "a filled band has no stable ferromagnet: negative energy")
check_close(magnon(12, 24, 40.0), -4 / 40 * 2, "large U: -J(1 - cos q) with J = 4t^2/U", tol=5e-3)
```

**Line by line.**

- At $q=0$ all denominators are $U-\omega$ and $\omega=0$ solves the equation for every $U$: rotating all spins costs nothing.
- For one electron per site the energy is *negative* at $q\ne0$. The ferromagnet isn't the ground state: superexchange prefers antiparallel spins. The ladder knows about this.
:::

:::quiz single
Why must the magnon energy vanish at $q=0$ in a ferromagnet without spin–orbit coupling?
- [ ] There are no magnons at $q=0$
- [x] Turning all spins together costs nothing
- [ ] Magnons are bosons
- [ ] Because of the lattice
> It's Goldstone's theorem. An approximation that gives a finite energy there is inconsistent.
:::

## 13.5 The Fermi polaron

A single $\dn$ particle in a sea of $\up$ particles is the cleanest many-body problem. With one $\up$ hole at most,

$$E=\epsilon_0+\frac1N\sum_{q<k_F}\left[\frac1U-\frac1N\sum_{k>k_F}\frac{1}{E+\epsilon_q-\epsilon_k-\epsilon_{q-k}}\right]^{-1},$$

that is, the T-matrix self-energy. For resonant attraction it gives $E=-0.607E_F$, and the best diagrammatic Monte Carlo $-0.615E_F$: agreement within 2 % at *infinite* scattering length. States with two holes nearly cancel each other.

:::quiz multi
Where would you choose a ladder instead of GW?
- [x] Nickel, with 0.6 holes per atom in the $d$ band
- [x] Dilute cold atoms
- [ ] The band gap of silicon
- [x] The 6 eV satellite of nickel (two bound holes)
> Silicon's gap is about long-range screening. In nickel two $d$ holes on one atom repel each other and form a bound state at the band's edge: the satellite. GW doesn't give it.
:::

## This module on one page

- Ladders for dilute and strong. Bubbles for dense and long-ranged.
- $T=U/(1-U\phi)$, $\Sigma=\sum TG$.
- $U_{\rm eff}$ stays finite for $U\to\infty$.
- Poles: bound pairs, Cooper pairs, doublons; in the particle–hole channel magnons and excitons.
- Two particles: exact.

| Common mistake | Better |
|---|---|
| Large $U$ means perturbation theory is hopeless | At low density expand in $k_Fa$ |
| Ladder near half filling | All channels are equally strong there |

## Challenge questions

**1.** Show that the interaction energy of first order in $T_0$ in three dimensions is $\frac{E_{int}}{N}=\frac{2}{3\pi}k_Fa\cdot E_F$.

:::answer
$\Sigma_\sigma=T_0n_{\bar\sigma}=\frac{4\pi\hbar^2a}{m}\frac n2$. Energy per particle $=\frac12\Sigma=\frac{\pi\hbar^2an}{m}$. With $n=\frac{k_F^3}{3\pi^2}$: $\frac{\hbar^2k_F^3a}{3\pi m}=\frac{2}{3\pi}k_Fa\,\frac{\hbar^2k_F^2}{2m}$. This equals $\frac35E_F\cdot\frac{10}{9\pi}k_Fa$, as in the text.
:::

**2.** The scattering length in two dimensions doesn't lead to a constant $T$. Why?

:::answer
$\phi$ diverges logarithmically at low energy, since the density of states is finite at the band bottom. So $T\sim\frac{4\pi\hbar^2/m}{\ln(1/k_F^2a^2)}$, which goes slowly to zero with the density: a strong force looks weaker and weaker.
:::

## Plan your project: a polaron on a lattice

Put one $\dn$ electron into 5 $\up$ electrons on a 4 × 4 square lattice (a closed shell). Find the energy shift by exact diagonalisation, and in Hartree–Fock, second order, and with the T-matrix (one-hole) equation, for $U=1,4,10,-4$.

**Plan before you code.** States: $\binom{16}5\times16=69\,888$. Work in real space with sparse matrices as in module 1.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

L, N, n = 4, 16, 5
site = lambda x, y: (x % L) + L * (y % L)
T1 = np.zeros((N, N))
for x in range(L):
    for y in range(L):
        for a in (site(x + 1, y), site(x, y + 1)):
            T1[site(x, y), a] = T1[a, site(x, y)] = -1.0

basis = [sum(1 << i for i in c) for c in combinations(range(N), n)]
index = {s: k for k, s in enumerate(basis)}
r, c, v = [], [], []
par = lambda s, j: 1 - 2 * (bin(s & ((1 << j) - 1)).count("1") & 1)
for k, s in enumerate(basis):
    for b in range(N):
        if s >> b & 1:
            q = s ^ (1 << b)
            for a in np.nonzero(T1[b])[0]:
                if not q >> a & 1:
                    r.append(index[q | (1 << int(a))]); c.append(k); v.append(T1[a, b] * par(s, b) * par(q, int(a)))
M = len(basis)
Tup = sp.csr_matrix((v, (r, c)), shape=(M, M))
occ = np.array([[s >> j & 1 for j in range(N)] for s in basis], float)
H0 = sp.kron(Tup, sp.identity(N)) + sp.kron(sp.identity(M), sp.csr_matrix(T1))
D = sp.diags(occ.ravel())

k = 2 * np.pi * np.arange(L) / L
K = [(a, b) for a in range(L) for b in range(L)]
eps = {q: -2 * (np.cos(k[q[0]]) + np.cos(k[q[1]])) for q in K}
order = sorted(K, key=lambda q: eps[q])
sea, empty = order[:n], order[n:]                            # Gamma and its four neighbours: a closed shell
E0 = sum(eps[q] for q in sea) + eps[(0, 0)]
sub = lambda a, b: ((a[0] - b[0]) % L, (a[1] - b[1]) % L)

def sigma(E, U, ladder):                                     # E: energy of the impurity
    s = U * n / N
    if ladder is None: return s
    s = 0
    for q in sea:
        phi = sum(1 / (E + eps[q] - eps[p] - eps[sub(q, p)]) for p in empty) / N
        s += (1 / (1 / U - phi) if ladder else U + U * U * phi) / N
    return s

print("   U    exact shift   Hartree-Fock   second order   T-matrix")
for U in (1.0, 4.0, 10.0, -4.0):
    ex = eigsh(H0 + U * D, k=1, which="SA", tol=1e-9)[0][0] - E0
    hf = sigma(0, U, None)
    e2 = sigma(eps[(0, 0)], U, False)
    E = eps[(0, 0)]
    for _ in range(400):
        E = 0.7 * E + 0.3 * (eps[(0, 0)] + sigma(E, U, True))
    print(f"{U:5.0f}   {ex:9.4f}     {hf:9.4f}      {e2:9.4f}      {E-eps[(0,0)]:9.4f}")
```

The program prints:

```text
   U    exact shift   Hartree-Fock   second order   T-matrix
    1      0.2836        0.3125         0.2820         0.2835
    4      0.8640        1.2500         0.7617         0.8594
   10      1.4042        3.1250         0.0732         1.3805
   -4     -1.8086       -1.2500        -1.7383        -1.7967
```

**Line by line.**

- The exact part repeats module 1 on a square lattice, with full signs.
- `sea` contains the five lowest momenta. The sixth level is well separated, so the free ground state is unique.
- For $U=1$ all methods agree reasonably. At $U=10$ Hartree–Fock is three times too large, second order has the wrong sign, and the T-matrix is within a few per cent of the exact value.
- For attraction the T-matrix is also the best, and slightly *above* the exact energy: with one hole at most it's a variational state (Chevy's wave function).
- No parameter was adjusted. Picking the right class of diagrams is worth more than going to higher order.
:::

**Going further.** Raise the number of $\up$ electrons towards 15 and see where the ladder loses its quality.

## The research frontier

Fermi polarons are now seen in doped 2D semiconductors, where excitons play the role of the impurity. T-matrix self-energies for Auger spectra and satellites are combined with GW in several solid-state codes.

**Read next.** Module 14: exchange of magnetic fluctuations.

## Sixteen books, one chapter

:::merge
all: Repeated collisions of a pair add up to a T-matrix that replaces the bare interaction at low density.
agd 4:13.2; 5:13.2 | contains Galitskii's theory of the dilute gas in its original style.
fetter 4:13.1,13.2; 11:13.1,13.2 | is the most explicit: hard spheres, then nuclear matter with Brueckner's method.
mattuck 10:13.1; 12:13.2; 17:13.3 | explains by counting hole lines why ladders win at low density.
mahan 5:13.4; 10:13.3 | uses ladders for local fields and Cooper pairing.
bruus 18:13.3 | derives the Cooper instability this way.
coleman 13:13.4; 14:13.3 | connects magnons and Cooper pairs with broken symmetry.
stefanucci 14:13.1,13.3 | defines the T-matrix on the contour, with exchange.
martin 15:13.1,13.4 | compares T-matrix and GW for nickel and for models.
kadanoff 13:13.1 | derives the ladder with pair propagators and its instability.
differ: Names. G-matrix (nuclear physics) forbids occupied intermediate states; T-matrix often includes hole–hole scattering as well.
:::

**Further reading on this topic**

:::books
fetter | Chapters 4 and 11 | Full derivations
martin | Chapter 15 | Use in solids
:::
