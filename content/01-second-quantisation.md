---
title: "Many Particles and Second Quantisation"
part: Part I · The Tools
focus: ★★★ Core
time: 7 h
summary: The language of the course and the models it is applied to. Why many interacting particles are hard; creation and annihilation operators; operators in second quantisation; the electron gas, the Hubbard model, the Anderson impurity model and electron–phonon models; the Hubbard dimer solved by hand and by computer; and what correlation means. Project - an exact-diagonalisation code for small Hubbard clusters.
tag: A bookkeeping for identical particles, and the handful of models everything else is tested on.
first: 1,2,3,5
---

A bar of copper holds $10^{23}$ electrons that repel each other. Nobody can write down their wave function. Even ten interacting electrons on ten sites have 63 504 states with equal numbers of up and down spins, and twenty on twenty sites already $3\times10^{10}$. Many-body theory asks for less: not the full wave function, but what a measurement sees. Most of the time that is how *one* particle moves among the others. The answer to that question is called the **self-energy**, and this course is about calculating it.

:::start
plain: A person walking through an empty hall takes the straight way. In a crowd the same person is slower, is pushed aside, and drags others along. You don't need to know everyone in the crowd to describe this. You need to know what the crowd does to the walker. That is the self-energy.
can: use creation and annihilation operators with the right signs
can: write down the standard models
can: solve two interacting electrons on two sites exactly
words: second quantisation, creation operator, annihilation operator, Fock space, Hubbard model, electron gas, Anderson impurity model, correlation, exact diagonalisation
:::

## 1.1 The plan of the course

One equation organises everything that follows:

$$G(\mathbf k,\omega)=\frac{1}{\omega-\epsilon_{\mathbf k}-\Sigma(\mathbf k,\omega)} .$$

$G$ tells how an added electron travels, $\epsilon_{\mathbf k}$ is its energy without the others, and the **self-energy** $\Sigma$ holds all effects of the rest of the world: other electrons, vibrations, impurities, leads, magnetic fluctuations, a pair condensate. Each scenario gives its own $\Sigma$, usually from one or two diagrams. The [Self-Energy Atlas](../atlas.html) lists them all.

:::widget spectral
:::

## 1.2 Creation and annihilation

Instead of asking "in which state is electron 17?", which has no meaning for identical particles, ask "how many electrons are in state $\alpha$?" For fermions the answer is 0 or 1. The operator $c^\dagger_\alpha$ adds an electron in state $\alpha$ and $c_\alpha$ removes one. All of Pauli's principle is in the rules

$$\{c_\alpha,c^\dagger_\beta\}=\delta_{\alpha\beta},\qquad\{c_\alpha,c_\beta\}=0,\qquad\{A,B\}=AB+BA .$$

So $c^\dagger_\alpha c^\dagger_\alpha=0$: no double occupation. Bosons follow the same rules with commutators, $[b_\alpha,b^\dagger_\beta]=\delta_{\alpha\beta}$. The number operator is $n_\alpha=c^\dagger_\alpha c_\alpha$.

On a computer the state is a string of bits. The sign comes from counting how many occupied states lie to the left (Jordan and Wigner). The library function `mb.fock(n)` builds the matrices.

:::exercise Check the algebra
Write `jw(n)` that returns the list of $2^n\times2^n$ matrices $c_0,\dots,c_{n-1}$ as a Kronecker product: $Z\otimes\dots\otimes Z\otimes a\otimes1\otimes\dots\otimes1$ with $a=\begin{pmatrix}0&1\\0&0\end{pmatrix}$ at place $k$ and $Z=\mathrm{diag}(1,-1)$ before it.

```python starter
import numpy as np

def jw(n):
    a, one = np.array([[0.0, 1], [0, 0]]), np.eye(2)
    ops = []
    for k in range(n):
        m = np.eye(1)
        for j in range(n):
            m = np.kron(m, a if j == k else one)
        ops.append(m)
    return ops
```

```python solution
import numpy as np

def jw(n):
    a, Z, one = np.array([[0.0, 1], [0, 0]]), np.diag([1.0, -1]), np.eye(2)
    ops = []
    for k in range(n):
        m = np.eye(1)
        for j in range(n):
            m = np.kron(m, Z if j < k else a if j == k else one)
        ops.append(m)
    return ops
```

```python tests
import numpy as np
c = jw(3); I = np.eye(8)
anti = lambda A, B: A @ B + B @ A
check(all(np.allclose(anti(c[i], c[j].T), I * (i == j)) for i in range(3) for j in range(3)), "{c_i, c_j^+} = delta_ij")
check(all(np.allclose(anti(c[i], c[j]), 0) for i in range(3) for j in range(3)), "{c_i, c_j} = 0")
check_close(np.sort(np.diag(sum(x.T @ x for x in c))), [0, 1, 1, 1, 2, 2, 2, 3], "the number operator counts bits")
```

**Line by line.**

- Without the string of $Z$ the operators of different sites *commute*: that would describe hard-core bosons, not electrons.
- $Z$ gives $-1$ for an occupied site: the sign for moving a new electron past an old one.
:::

:::quiz single
What is $c^\dagger_1c^\dagger_2+c^\dagger_2c^\dagger_1$?
- [ ] The number operator
- [ ] $2c^\dagger_1c^\dagger_2$
- [ ] 1
- [x] Zero
> Creation operators of fermions anticommute. Exchanging two electrons changes the sign of the state, which is Pauli's principle.
:::

## 1.3 Operators

An operator that acts on one particle, such as kinetic energy, and one that acts on pairs, such as the Coulomb repulsion, become

$$H=\sum_{\alpha\beta}h_{\alpha\beta}\,c^\dagger_\alpha c_\beta+\frac12\sum_{\alpha\beta\gamma\delta}V_{\alpha\beta\gamma\delta}\,c^\dagger_\alpha c^\dagger_\beta c_\delta c_\gamma ,\qquad V_{\alpha\beta\gamma\delta}=\bra{\alpha\beta}V\ket{\gamma\delta}.$$

Note the reversed order of the last two. The first term moves particles one at a time. If it's the only one, the problem is solved by diagonalising the matrix $h$. The second one is the many-body problem: it needs *two* particles, and everything becomes linked with everything.

:::quiz single
$H=\sum_k\epsilon_kc^\dagger_kc_k$ describes $10^{23}$ electrons. Is it a many-body problem in the sense of this course?
- [x] No, each electron moves independently, and filling levels solves it
- [ ] Only at finite temperature
- [ ] Yes, because of the large number
- [ ] Only in three dimensions
> Without interaction the many-electron states are just lists of filled levels. The difficulty starts with four operators in one term.
:::

## 1.4 The models

**Electron gas** (jellium). Electrons in a uniform positive background, with $V(q)=4\pi e^2/q^2$. One number describes it, the mean distance in Bohr radii $r_s$, with $\frac43\pi(r_sa_0)^3=1/n$. Metals have $r_s=2$ to 6. Kinetic energy goes as $1/r_s^2$ and Coulomb energy as $1/r_s$: *dense* electrons are weakly interacting.

**Hubbard model.** Electrons hop between neighbouring sites and pay $U$ when two meet:

$$H=-t\sum_{\langle ij\rangle\sigma}\left(c^\dagger_{i\sigma}c_{j\sigma}+\text{h.c.}\right)+U\sum_in_{i\up}n_{i\dn}.$$

**Anderson impurity model.** One interacting site in a sea of free electrons: $H=\sum\epsilon_kc^\dagger_{k\sigma}c_{k\sigma}+\epsilon_d\sum n_{d\sigma}+Un_{d\up}n_{d\dn}+\sum V_k(c^\dagger_{k\sigma}d_\sigma+\text{h.c.})$. It leads to the Kondo effect (module 20) and is the core of DMFT (module 21).

**Electrons and phonons** (Fröhlich, Holstein): $H=\sum\epsilon_kc^\dagger_kc_k+\sum\omega_qb^\dagger_qb_q+\sum g_q\,c^\dagger_{k+q}c_k(b_q+b^\dagger_{-q})$.

:::quiz multi
Which statements about the parameter $r_s$ are true?
- [ ] Sodium with $r_s\approx4$ is a weakly interacting system in the sense of perturbation theory
- [x] At very large $r_s$ the electrons are expected to form a crystal
- [x] A small $r_s$ means a dense gas
- [x] The interaction is relatively more important at large $r_s$
> Interaction energy over kinetic energy is of the order of $r_s$. Real metals lie at 2 to 6, not small at all. That simple metals look simple nevertheless is a success story of many-body theory (screening, Fermi liquid). The Wigner crystal is expected near $r_s\approx100$.
:::

## 1.5 Two electrons on two sites

The **Hubbard dimer** is the hydrogen atom of this course. Take two electrons with opposite spins on two sites. The triplet can't have two electrons on one site, so its energy is 0. For the singlets use the states $\ket{s}=\frac1{\sqrt2}(\ket{\up,\dn}-\ket{\dn,\up})$ and $\ket{+}=\frac1{\sqrt2}(\ket{\up\dn,0}+\ket{0,\up\dn})$:

$$H=\begin{pmatrix}0&-2t\\-2t&U\end{pmatrix},\qquad E_0=\frac{U-\sqrt{U^2+16t^2}}{2}.$$

- $U\ll t$: $E_0\approx-2t+U/2$. Both electrons sit in the bonding orbital, and half of the time they meet.
- $U\gg t$: $E_0\approx-4t^2/U$. The electrons avoid each other, one on each site, with antiparallel spins. The energy difference to the triplet, $J=4t^2/U$, is the **superexchange** behind antiferromagnetism.

:::widget dimer
:::

**Correlation** is what a single list of filled orbitals can't describe. In the bonding orbital the chance to find both electrons on one site is 1/2, whatever $U$. The true state lowers it: electrons know where the others are.

:::exercise Double occupancy
From the Hellmann–Feynman theorem $\langle n_{\up}n_{\dn}\rangle$ summed over both sites is $\partial E_0/\partial U$. Write `docc(U, t)` for the *per-site* value, and `docc_ed(U, t)` from exact diagonalisation with `mb.hubbard`.

```python starter
import numpy as np
import mb

def docc(U, t=1.0):
    return 0.25

def docc_ed(U, t=1.0):
    return 0.25
```

```python solution
import numpy as np
import mb

def docc(U, t=1.0):
    return 0.25 * (1 - U / np.sqrt(U**2 + 16 * t**2))

def docc_ed(U, t=1.0):
    H, c = mb.hubbard([[0, -t], [-t, 0]], U, mu=U / 2)
    e, v = np.linalg.eigh(H)
    g = v[:, 0]
    return g @ (c[0].T @ c[0] @ c[2].T @ c[2]) @ g
```

```python tests
import numpy as np
check_close(docc(0), 0.25, "no interaction: 1/4")
check_close([docc(u) for u in (1, 4, 10)], [docc_ed(u) for u in (1, 4, 10)], "formula and diagonalisation agree", tol=1e-9)
check_close(docc(40) * 40**2, 2.0, "for large U it falls as 2 t^2 / U^2", tol=0.02)
```

**Line by line.**

- `mu = U/2` puts the two-electron state lowest (half filling), so column 0 is the wanted ground state.
- Orbitals 0 and 1 are spin up on sites 1 and 2, orbitals 2 and 3 spin down.
- Differentiate $E_0$ and divide by two sites to get the formula.
:::

:::quiz single
In the large-$U$ dimer the singlet lies below the triplet by $4t^2/U$. Why can the triplet not gain this energy?
- [ ] Its spins repel each other magnetically
- [x] Pauli's principle forbids the virtual hop onto an occupied site with equal spin
- [ ] It has more kinetic energy
- [ ] It can, but more slowly
> Superexchange is a virtual visit to the neighbour. It's open only for opposite spins, so antiferromagnetic neighbours win.
:::

## This module on one page

- Second quantisation counts particles in states. Signs come from anticommutation.
- One-body terms are easy, two-body terms are the problem.
- Models: electron gas ($r_s$), Hubbard ($U/t$), Anderson impurity, electron–phonon.
- The dimer: $E_0=\frac12(U-\sqrt{U^2+16t^2})$, and $J=4t^2/U$.
- Correlation: what one Slater determinant can't express.

| Common mistake | Better |
|---|---|
| Forgetting the sign string | Test $\{c_i,c_j^\dagger\}=\delta_{ij}$ |
| Double counting in $\frac12\sum V$ | Keep the factor ½ and the operator order |

## Challenge questions

**1.** Why does exact diagonalisation stop at about 20 sites?

:::answer
At half filling the number of states is $\binom{L}{L/2}^2\approx\frac{2\cdot4^{L}}{\pi L}$: 63 504 for 10 sites, $1.7\times10^8$ for 16 and $3.4\times10^{10}$ for 20. Symmetries gain a factor of 100 or so. Every two more sites cost a factor of 16. Green's function methods scale as a *power* of the size instead, and pay with approximations.
:::

**2.** Show that a filled band contributes only a constant to the Hartree–Fock energy of the others.

:::answer
For a filled band $\langle c^\dagger_{k\sigma}c_{k\sigma}\rangle=1$ for every $k$. The mean field it creates doesn't depend on the state of the partially filled band as long as the filled one stays filled. It renormalises $h_{\alpha\beta}$. This is why we can write models for the few bands near the Fermi level. The *response* of the filled bands (screening) does remain, and it reduces the interaction $V$ to the smaller $U$ of the model.
:::

## Plan your project: an exact-diagonalisation code

Write a program for the Hubbard chain with a sparse Hamiltonian in the basis of bit strings, for fixed numbers of up and down electrons. Compute ground-state energies for 2 to 8 sites, the double occupancy, and the charge gap $\Delta_c=E(N+1)+E(N-1)-2E(N)$. Compare the energy per site with the exact infinite chain at $U=4t$ (Lieb and Wu): $-0.5737t$.

**Plan before you code.** State = (up string, down string). Hopping acts on one string only, so $H=T_\up\otimes1+1\otimes T_\dn+U\,\mathrm{diag}(\text{number of common bits})$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

def strings(L, n):
    return [sum(1 << i for i in c) for c in combinations(range(L), n)]

def hop(L, basis, periodic):
    """Hopping matrix for one spin in the basis of bit strings."""
    index = {s: k for k, s in enumerate(basis)}
    rows, cols, vals = [], [], []
    bonds = [(i, i + 1) for i in range(L - 1)] + ([(L - 1, 0)] if periodic and L > 2 else [])
    for k, s in enumerate(basis):
        for i, j in bonds:
            for a, b in ((i, j), (j, i)):                     # c_a^+ c_b
                if s >> b & 1 and not s >> a & 1:
                    lo, hi = min(a, b), max(a, b)
                    between = (s >> (lo + 1)) & ((1 << (hi - lo - 1)) - 1)
                    rows.append(index[s ^ (1 << a) ^ (1 << b)]); cols.append(k)
                    vals.append(-1.0 if bin(between).count("1") % 2 == 0 else 1.0)
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(basis),) * 2)

def ground(L, nu, nd, U, periodic=False):
    A, B = strings(L, nu), strings(L, nd)
    docc = np.array([[bin(a & b).count("1") for b in B] for a in A], float).ravel()
    H = sp.kron(hop(L, A, periodic), sp.identity(len(B))) + sp.kron(sp.identity(len(A)), hop(L, B, periodic)) + U * sp.diags(docc)
    if H.shape[0] < 50:
        e, v = np.linalg.eigh(H.toarray())
    else:
        e, v = eigsh(H, k=1, which="SA")
    return e[0], (v[:, 0] ** 2 @ docc) / L, H.shape[0]

U = 4.0
print(" L   states    E/L (open)   double occ.   charge gap")
for L in (2, 4, 6, 8):
    n = L // 2
    e, d, dim = ground(L, n, n, U)
    gap = ground(L, n + 1, n, U)[0] + ground(L, n - 1, n, U)[0] - 2 * e
    print(f"{L:2d}  {dim:7d}   {e/L:9.4f}   {d:9.4f}   {gap:9.4f}")
print("dimer formula:", round((U - np.sqrt(U**2 + 16)) / 4, 4))
e6, e8 = ground(6, 3, 3, U)[0], ground(8, 4, 4, U)[0]
print("bulk energy from the difference of two chains:", round((e8 - e6) / 2, 4), "  (infinite chain: -0.5737)")
print("ring of 6 sites:", round(ground(6, 3, 3, U, True)[0] / 6, 4))
```

The program prints:

```text
 L   states    E/L (open)   double occ.   charge gap
 2        4     -0.4142      0.0732      3.6569
 4       36     -0.4883      0.0849      2.6600
 6      400     -0.5154      0.0896      2.2164
 8     4900     -0.5295      0.0922      1.9704
dimer formula: -0.4142
bulk energy from the difference of two chains: -0.5716   (infinite chain: -0.5737)
ring of 6 sites: -0.6115
```

**Line by line.**

- `strings` lists all ways to place $n$ electrons of one spin on $L$ sites.
- The sign in `hop` counts electrons that are passed. For neighbours in an open chain it's always $+$. For the bond that closes a ring it matters.
- `kron` builds the full matrix from the two one-spin parts, and stays sparse.
- Energies per site of open chains converge slowly, since the two ends count. The *difference* of two lengths cancels the ends and lands close to the exact result.
- The charge gap shrinks with length but stays finite: the half-filled chain is a Mott insulator for every $U>0$.
:::

**Going further.** Add a magnetic field or a second orbital, or use the program as the exact reference for modules 10 and 12.

## The research frontier

Exact answers on small clusters, density-matrix renormalisation on long chains and neural-network wave functions on medium-size lattices now define the benchmarks against which every self-energy is judged.

**Read next.** Module 2: Green's functions for one particle.

## Sixteen books, one chapter

:::merge
all: Occupation numbers replace labelled particles, and one- and two-body operators get a universal form.
mattuck 0:1.1; 7:1.2,1.3 | begins with a chapter that needs no mathematics, and explains occupation numbers when they are finally needed.
mahan 1:1.2,1.3,1.4 | runs quickly through phonons, electrons, spins and photons as preparation.
agd 1:1.3 | gives second quantisation in a few pages, after an overview of excitations.
fetter 1:1.2,1.3,1.4 | derives everything carefully from the Schrödinger equation, with the electron gas as example.
bruus 1:1.2,1.3; 2:1.4 | is the most systematic, with the electron gas right behind it.
coleman 1:1.1; 2:1.2; 3:1.2,1.3; 4:1.4 | adds the idea of fields and of scale, with many small examples.
altland 1:1.2; 2:1.2,1.3,1.4 | comes from classical fields and reaches the Hubbard model fast.
stefanucci 1:1.2,1.3; 2:1.4,1.5 | is strong on model Hamiltonians, with exact solutions of small ones.
martin 1:1.1; 2:1.5; 3:1.4,1.5; 6:1.5 | asks what correlation is and where one sees it. The dimer runs through the whole book.
negele 1:1.2,1.3 | introduces Fock space and coherent states together.
fradkin 2:1.4 | studies the symmetries of the Hubbard model.
auerbach 1:1.4; 3:1.4 | derives the lattice models from Coulomb's law.
differ: Order of labels in V and factors of ½. Compare the formula for the Hartree energy before you mix results.
:::

**Further reading on this topic**

:::books
mattuck | Chapters 0 and 7 | Start here if the subject is new
martin | Chapters 2 and 3 | Correlation in real materials and in models
:::
