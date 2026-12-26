---
title: "Many-Body Green's Functions"
part: Part I · The Tools
focus: ★★★ Core
time: 7 h
summary: The Green's function of interacting particles and what it measures. Definitions of retarded, greater and lesser functions; the Lehmann representation; the spectral function, its sum rules and its link to photoemission; occupation and total energy from G; the exact spectrum of the Hubbard atom and dimer; equation of motion and why it never closes; and the quasiparticle peak. Project - the spectral function of a Hubbard ring by exact diagonalisation.
tag: Add or remove one electron and ask what the system does. The answer is a spectrum that experiments measure.
first: 1,2,3,4
---

With interaction there is no list of one-electron energies any more. But we can still *add* an electron, or take one out, and see how the system reacts. That is exactly what photoemission and tunnelling experiments do, and what the many-body Green's function describes.

:::start
plain: Drop a pebble in a quiet pond and one clean ring appears. Drop it in choppy water, and the ring gets blurred and mixes with other waves. The spectral function is the record of such a test: how much of the clean ring is left, and where the rest has gone.
can: define G for interacting systems
can: read a spectral function and check its sum rules
can: get occupation and total energy from it
words: spectral function, Lehmann representation, sum rule, photoemission, greater and lesser functions, quasiparticle, equation of motion, satellite
:::

## 3.1 Definitions

For fermions at temperature $1/\beta$, with averages over the thermal state:

$$G^R_{\alpha\beta}(t)=-\ii\theta(t)\langle\{c_\alpha(t),c^\dagger_\beta(0)\}\rangle,$$
$$G^>_{\alpha\beta}(t)=-\ii\langle c_\alpha(t)c^\dagger_\beta(0)\rangle,\qquad G^<_{\alpha\beta}(t)=\ii\langle c^\dagger_\beta(0)c_\alpha(t)\rangle .$$

$G^>$ follows an added electron, $G^<$ a removed one (a hole), and $G^R=\theta(t)(G^>-G^<)$ contains both. In equilibrium one function is enough, the **spectral function**

$$A(\omega)=-\frac1\pi\Im G^R(\omega),\qquad G^<(\omega)=2\pi\ii f(\omega)A(\omega),\qquad G^>(\omega)=-2\pi\ii[1-f(\omega)]A(\omega).$$

Here and below energies are measured from the chemical potential.

## 3.2 The Lehmann representation

Insert exact many-body states $\ket m$ with energies $E_m$ and weights $p_m=\ee^{-\beta E_m}/Z$:

$$G_{\alpha\alpha}(z)=\sum_{mn}\frac{(p_m+p_n)\,|\bra m c_\alpha\ket n|^2}{z-(E_n-E_m)} .$$

At $T=0$ the poles are at $E_n(N+1)-E_0(N)$ and $E_0(N)-E_n(N-1)$: energies to **add** and to **remove** an electron. In a large system they merge into a continuum. Four consequences hold for *every* interacting system:

- $A(\omega)\ge0$.
- $\int A(\omega)\,\dd\omega=1$, because $\{c,c^\dagger\}=1$.
- $G(z)$ has no poles or cuts off the real axis.
- $\int\omega A_k(\omega)\,\dd\omega=\epsilon_k+\Sigma^{HF}_k$: the centre of gravity is the Hartree–Fock energy (module 6).

:::exercise A Lehmann sum
Write `lehmann(H, c, z, beta)` for $\langle\langle c;c^\dagger\rangle\rangle(z)$ from full diagonalisation. (The library has a version. Write your own.)

```python starter
import numpy as np

def lehmann(H, c, z, beta):
    e, v = np.linalg.eigh(H)
    p = np.exp(-beta * (e - e[0])); p /= p.sum()
    m = v.T @ c @ v
    return sum(p[a] * m[a, b] ** 2 / (z - (e[b] - e[a])) for a in range(len(e)) for b in range(len(e)))
```

```python solution
import numpy as np

def lehmann(H, c, z, beta):
    e, v = np.linalg.eigh(H)
    p = np.exp(-beta * (e - e[0])); p /= p.sum()
    m = v.T @ c @ v
    return sum((p[a] + p[b]) * m[a, b] ** 2 / (z - (e[b] - e[a])) for a in range(len(e)) for b in range(len(e)))
```

```python tests
import numpy as np, mb
H, c = mb.hubbard([[0, -1.0], [-1.0, 0]], 3.0, 1.0)
z = 0.4 + 0.3j
check_close(lehmann(H, c[0], z, 5.0), mb.lehmann(H, c[0], c[0].T, z, 5.0), "agrees with the library", tol=1e-9)
check_close(1e6j * lehmann(H, c[0], 1e6j, 5.0), 1, "G -> 1/z: total weight 1", tol=1e-5)
H, c = mb.hubbard([[0.7]], 0.0, 0.0)
check_close(lehmann(H, c[0], z, 2.0), 1 / (z - 0.7), "no interaction: one pole", tol=1e-10)
```

**Line by line.**

- `m[a, b]` is $\bra ac\ket b$: state $b$ has one electron more than $a$.
- The weight $p_a+p_b$ collects the two orders of the anticommutator. The starter keeps only the added electron. That is $G^>$, and its weight isn't 1.
:::

:::quiz multi
Which properties hold for the exact spectral function of any interacting electron system?
- [ ] It has a single peak
- [ ] It is symmetric about the Fermi level
- [x] It's never negative
- [x] Its area is one for each orbital
> Positivity and normalisation follow from the Lehmann representation. Shape and symmetry depend on the system.
:::

## 3.3 The spectral function and experiments

Without interaction $A(\mathbf k,\omega)=\delta(\omega-\epsilon_{\mathbf k})$. With interaction the peak moves, broadens, loses weight, and side structures appear. **Photoemission** (ARPES) measures the occupied part: $I(\mathbf k,\omega)\propto|M|^2f(\omega)A(\mathbf k,\omega)$. Inverse photoemission measures the empty part, tunnelling the sum over $\mathbf k$.

In terms of the self-energy

$$A(\mathbf k,\omega)=\frac1\pi\frac{|\Im\Sigma|}{[\omega-\epsilon_{\mathbf k}-\Re\Sigma]^2+[\Im\Sigma]^2} .$$

One can go backwards: from a measured $A$ get $G$ by a Kramers–Kronig transform and then $\Sigma=\omega-\epsilon-G^{-1}$.

:::quiz single
A photoemission peak at 0.3 eV below the Fermi level has a width that shrinks when the sample is cooled and a broad hump 1 eV further down. What is the hump most likely?
- [ ] An error of the detector
- [ ] The kinetic energy
- [x] A satellite: the hole was left together with an excitation of about 1 eV
- [ ] A second Fermi level
> Removing an electron can shake up a plasmon, phonon or magnetic excitation. Its energy is missing from the outgoing electron, so the feature appears deeper.
:::

## 3.4 What G knows

Every one-body quantity: $\langle c^\dagger_\beta c_\alpha\rangle=\int f(\omega)A_{\alpha\beta}(\omega)\,\dd\omega$. For instance the occupation $n_{\mathbf k}$, which is *not* a step function with interaction.

Remarkably also the **total energy**, although it contains a two-body term. From the equation of motion (Galitskii and Migdal):

$$E=\frac12\sum_{\mathbf k\sigma}\int f(\omega)\,(\omega+\epsilon_{\mathbf k})\,A(\mathbf k,\omega)\,\dd\omega ,$$

with $\omega$ and $\epsilon_{\mathbf k}$ measured on the same scale (here without $\mu$ subtracted). Without interaction $\omega=\epsilon$ and the usual sum comes back. What a one-particle $G$ *can't* tell are response functions, such as optical absorption: they need two-particle functions (modules 11, 15, 25).

:::exercise Energy of the dimer from its spectrum
Use the Lehmann poles of the Hubbard dimer (site orbitals, half filling, $T\to0$). Write `gm_energy(U)` that builds the matrix $h$ and sums $\frac12\sum_\sigma\sum_{\text{poles}<0}\mathrm{Tr}[(\omega+\mu+h)\,W]$, where $W_{ij}=\bra{n}c_i\ket{0}\bra{n}c_j\ket{0}$ for removal states $n$ and $\omega=E_0-E_n$.

```python starter
import numpy as np, mb

def gm_energy(U, t=1.0):
    h = np.array([[0, -t], [-t, 0]])
    H, c = mb.hubbard(h, U, U / 2)
    e, v = np.linalg.eigh(H)
    return e[0]
```

```python solution
import numpy as np, mb

def gm_energy(U, t=1.0):
    h = np.array([[0, -t], [-t, 0]])
    mu = U / 2
    H, c = mb.hubbard(h, U, mu)
    e, v = np.linalg.eigh(H)
    total = 0.0
    for s in (0, 2):                                      # spin up: orbitals 0,1; spin down: 2,3
        a = np.array([v.T @ c[s + i] @ v[:, 0] for i in range(2)])     # <n| c_i |0>
        for n in range(len(e)):
            W = np.outer(a[:, n], a[:, n])
            w = e[0] - e[n]                               # removal energy, measured from mu
            total += 0.5 * np.trace((w + mu) * W + h @ W)
    return total
```

```python tests
import numpy as np
ex = lambda U: (U - np.sqrt(U**2 + 16)) / 2
check_close([gm_energy(u) for u in (0.0, 2.0, 8.0)], [ex(u) for u in (0.0, 2.0, 8.0)], "the one-particle G gives the exact total energy", tol=1e-9)
```

**Line by line.**

- `a[i, n]` is the amplitude to reach state $n$ by removing an electron from site $i$.
- $\omega+\mu$ restores the absolute energy scale.
- `e[0]` itself (the starter) contains $-\mu N$. More importantly, the exercise shows that no two-body information is needed.
:::

:::quiz single
Which quantity can't be obtained from the one-particle Green's function alone?
- [x] The optical absorption spectrum
- [ ] The density
- [ ] The momentum distribution
- [ ] The total energy
> Absorption creates an electron and a hole, which needs a two-particle function. The energy is a lucky exception, by the Galitskii–Migdal formula.
:::

## 3.5 Two exact spectra

**The atom.** One site with $U$, at half filling: adding a second electron costs $U$, removing one gives back nothing. Two peaks at $\pm U/2$ with weight $\frac12$ each:

$$G(\omega)=\frac{1/2}{\omega-U/2}+\frac{1/2}{\omega+U/2}=\frac{1}{\omega-\dfrac{U^2}{4\omega}} .$$

So measured from $\mu$ (with the constant Hartree part $U/2$ absorbed) $\Sigma(\omega)=\frac{U^2}{4\omega}$. No matter how small $U$ is, $\Sigma$ diverges at $\omega=0$.

**The dimer** at half filling. For the bonding orbital the exact self-energy is

$$\Sigma_b(\omega)=\frac{U}{2}+\frac{U^2/4}{\omega-3t},\qquad\Sigma_a(\omega)=\frac U2+\frac{U^2/4}{\omega+3t}\qquad(T=0,\ \omega\text{ from }\mu).$$

$G_b$ has two poles: a main line that starts at $-t$, and a satellite. We'll meet this result again in module 10.

## 3.6 The equation of motion

Differentiate: $\ii\partial_tc=[c,H]$. For the Hubbard model

$$(\omega-\epsilon_k)\,G_{k}(\omega)=1+U\,\langle\langle n_{i\dn}c_{i\up};c^\dagger\rangle\rangle_k .$$

The one-particle function is linked to a *two-particle* function, that one to a three-particle function, and so on. The hierarchy never ends. All of many-body theory is a collection of ideas for closing it:

- define $\Sigma G=U\langle\langle n_\dn c_\up;c^\dagger\rangle\rangle$ and expand $\Sigma$ in diagrams (modules 5 to 18),
- or cut the chain of equations by a guess for a higher function (module 23),
- or solve a small part exactly and embed it (module 21).

## This module on one page

- $A(\omega)=-\Im G^R/\pi$: positive, area 1, measured by photoemission and tunnelling.
- Poles are energies of adding and removing one electron.
- $G$ gives occupations and the total energy.
- Atom: $\Sigma=U^2/4\omega$. Dimer: one pole at $\pm3t$.
- The equation of motion links $G$ to two-particle functions.

| Common mistake | Better |
|---|---|
| Reading each peak as "a band" | Satellites are many-body states |
| Forgetting $p_n$ in the Lehmann weight | Check that the area is 1 |

## Challenge questions

**1.** Show that $n_{\mathbf k}<1$ inside the Fermi surface with interaction.

:::answer
$n_k=\int f A_k$. The Lehmann sum has weight at positive energies whenever $\bra{n}c_k^\dagger\ket0\ne0$ for some state $n$, that is, if the ground state contains components with $k$ empty. Any interaction that scatters pairs out of the Fermi sea creates those. So part of the weight of a "filled" state lies above the Fermi level.
:::

**2.** A peak at $E$ with area $Z=0.4$ and Lorentzian width. Where is the other 60 %?

:::answer
In the incoherent part: a background and satellites, possibly spread over several electronvolts. Sum rules help to find it: total area 1, and the first moment equal to the Hartree–Fock energy. If the main peak moved up, the background must lie below on average.
:::

## Plan your project: spectra of a Hubbard ring

Compute $A(k,\omega)$ for a half-filled Hubbard ring of 6 sites with $U=0$, 4 and 10 at $T=0$ by Lanczos-type continued fractions or full diagonalisation in the sectors with one electron more and less. Print peak positions and weights at $k=0,\pi/3,2\pi/3,\pi$, the gap and $n_k$.

**Plan before you code.** Use the strings of module 1. $c^\dagger_{k}\ket0$ is a vector in the $(N_\up+1,N_\dn)$ sector (400 → 300 states). Diagonalise there. $c_k=\frac1{\sqrt L}\sum_j\ee^{-\ii kj}c_j$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations

L = 6
S = {n: [sum(1 << i for i in c) for c in combinations(range(L), n)] for n in (2, 3, 4)}
IDX = {n: {s: k for k, s in enumerate(S[n])} for n in S}
par = lambda s, j: 1 - 2 * (bin(s & ((1 << j) - 1)).count("1") % 2)          # sign from electrons to the left

def hop(n):
    T = np.zeros((len(S[n]),) * 2)
    for k, s in enumerate(S[n]):
        for i in range(L):
            for a, b in ((i, (i + 1) % L), ((i + 1) % L, i)):                 # c_a^+ c_b
                if s >> b & 1 and not s >> a & 1:
                    r = s ^ (1 << b)
                    T[IDX[n][r ^ (1 << a)], k] -= par(s, b) * par(r, a)
    return T

def ham(nu, nd, U):
    d = np.array([[bin(a & b).count("1") for b in S[nd]] for a in S[nu]], float).ravel()
    return np.kron(hop(nu), np.eye(len(S[nd]))) + np.kron(np.eye(len(S[nu])), hop(nd)) + U * np.diag(d)

def ladder(k, up):                                                            # c_k^+ (up=1) or c_k (up=0) on the spin-up strings
    n2 = 4 if up else 2
    M = np.zeros((len(S[n2]), len(S[3])), complex)
    for q, s in enumerate(S[3]):
        for j in range(L):
            if (s >> j & 1) != up:
                M[IDX[n2][s ^ (1 << j)], q] += par(s, j) * np.exp((1j if up else -1j) * k * j) / np.sqrt(L)
    return M

for U in (0.0, 4.0, 10.0):
    e0, v0 = np.linalg.eigh(ham(3, 3, U)); g = v0[:, 0]
    ep, vp = np.linalg.eigh(ham(4, 3, U)); em, vm = np.linalg.eigh(ham(2, 3, U))
    print(f"\nU = {U:.0f}: E0/L = {e0[0]/L:.4f}, gap = {ep[0]+em[0]-2*e0[0]:.4f}")
    print("  k/pi   n_k     strongest removal peak (energy, weight)   strongest addition peak")
    for m in range(4):
        k = 2 * np.pi * m / L
        ga, gr = [(np.kron(ladder(k, u), np.eye(20)) @ g) for u in (1, 0)]
        wa, wr = abs(vp.T @ ga) ** 2, abs(vm.T @ gr) ** 2
        def top(e, w):                                                        # merge degenerate levels
            r = {}
            for a, b in zip(np.round(e, 5), w):
                r[a] = r.get(a, 0) + b
            a = max(r, key=r.get)
            return a, r[a]
        a, r = top(ep - e0[0] - U / 2, wa), top(e0[0] - em - U / 2, wr)
        show = lambda q: f"{q[0]:+7.3f}, {q[1]:.3f}" if q[1] > 1e-6 else "      -       "
        print(f"  {m/3:.2f}  {wr.sum():.3f}   {show(r):>26s}   {show(a):>32s}")
        assert abs(wa.sum() + wr.sum() - 1) < 1e-9
```

The program prints:

```text

U = 0: E0/L = -1.3333, gap = 2.0000
  k/pi   n_k     strongest removal peak (energy, weight)   strongest addition peak
  0.00  1.000                -2.000, 1.000                           -       
  0.33  1.000                -1.000, 1.000                           -       
  0.67  0.000                     -                             +1.000, 1.000
  1.00  0.000                     -                             +2.000, 1.000

U = 4: E0/L = -0.6115, gap = 2.6275
  k/pi   n_k     strongest removal peak (energy, weight)   strongest addition peak
  0.00  0.923                -2.012, 0.563                      +4.344, 0.070
  0.33  0.869                -1.314, 0.760                      +2.597, 0.086
  0.67  0.131                -2.597, 0.086                      +1.314, 0.760
  1.00  0.077                -4.344, 0.070                      +2.012, 0.563

U = 10: E0/L = -0.2774, gap = 7.0973
  k/pi   n_k     strongest removal peak (energy, weight)   strongest addition peak
  0.00  0.751                -5.306, 0.508                      +6.448, 0.218
  0.33  0.653                -3.549, 0.412                      +4.450, 0.210
  0.67  0.347                -4.450, 0.210                      +3.549, 0.412
  1.00  0.249                -6.448, 0.218                      +5.306, 0.508
```

**Line by line.**

- `par` gives the fermion sign, now needed because the ring closes on itself.
- `ladder` maps the ground state into the sectors with one more or one fewer up electron. The assertion is the sum rule: added plus removed weight is 1.
- At $U=0$ each $k$ has a single peak with weight 1 at $-2\cos k$. (Without interaction the ring with 6 sites has a gap between filled and empty levels simply because it's small.)
- At $U=4$ the peaks have moved apart and lost weight, and $n_k$ is no longer 0 or 1.
- At $U=10$ even $k=\pi$, empty without interaction, has a good amount of removal weight: the lower Hubbard band extends over the whole zone. The gap is of the order of $U$.
:::

**Going further.** Extract $\Sigma(k,\omega)$ from $G$ and look for its strong pole near $\omega=0$.

## The research frontier

Laser-based ARPES reaches 1 meV resolution and beams smaller than a micrometre. Time-resolved versions follow $A(k,\omega)$ during femtoseconds after a pulse. Cold-atom experiments measure the same function for the Hubbard model itself.

**Read next.** Module 4: imaginary time, where calculations become easy.

## Sixteen books, one chapter

:::merge
all: Adding and removing a particle defines G, and its spectral function is positive, normalised and measurable.
mattuck 4:3.1; 9:3.1,3.2,3.4 | first gives the picture of particles and holes, then the formal definition and spectral representation.
fetter 3:3.1,3.2,3.4 | has the classical derivation, with the total-energy formula.
agd 2:3.1,3.2 | derives analytic properties in a few lines.
mahan 2:3.1; 3:3.2,3.3 | lists six Green's functions and their relations.
bruus 8:3.1,3.2,3.3; 9:3.6 | explains tunnelling spectroscopy and gives the equation of motion its own chapter.
coleman 5:3.1,3.2,3.3 | connects the function with experiments.
economou 10:3.1; 11:3.2,3.4 | builds on the one-particle case.
stefanucci 6:3.2,3.3,3.4 | collects exact results, with a careful account of photoemission.
martin 5:3.1,3.2; 7:3.3 | defines correlation functions generally and discusses what a quasiparticle is.
negele 5:3.1,3.2 | connects Green's functions with observables.
kadanoff 1:3.1; 2:3.3,3.4 | reads all thermodynamics from G> and G<.
differ: Factors of 2π and signs in A. Here ∫A dω = 1. Others use A = −2 Im G with ∫A dω/2π = 1.
:::

**Further reading on this topic**

:::books
bruus | Chapters 8 and 9 | Definitions and equation of motion
stefanucci | Chapter 6 | Exact results in one place
:::
