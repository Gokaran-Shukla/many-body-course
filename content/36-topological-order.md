---
title: "Topological Order: Hall Liquids, Anyons, Gauge Fields"
part: Part VIII · Magnets and Topological Matter
focus: ★★ Important
time: 7 h
summary: Phases that no order parameter describes. Topological numbers from Green's functions; the fractional quantum Hall effect, Laughlin's state and composite fermions; anyons and Chern–Simons fields; edges as chiral Luttinger liquids; gauge theories, dimers, the toric code and string condensation; topological insulators and entanglement. Project - Laughlin's state by exact diagonalisation, its edge, and the entropy of the toric code.
tag: Some liquids of electrons differ from each other in nothing you can see locally. Their edges and their particles tell.
first: 1,2,4
---

Module 31 sorted phases by broken symmetries and flows. Since 1982 we know states that differ although their symmetries are the same.

:::start
plain: A rope with a knot and a rope without one look the same if you examine any short piece. You must follow the whole rope, or look at its ends. Topological phases are knotted in this sense, and their ends, the edges, always carry current.
can: compute a topological number from a Green's function
can: explain fractional charge and statistics
can: count edge states and ground states
words: topological order, quantum Hall effect, Laughlin state, composite fermion, fractional charge, anyon, Chern–Simons theory, chiral Luttinger liquid, toric code, string condensation, topological insulator, entanglement entropy
:::

## 36.1 Topological numbers from G

For free electrons the Hall conductance is an integer, the **Chern number** of the filled bands, $\sigma_{xy}=\frac{e^2}hC$ (module 25). With interactions one uses the full Green's function:

$$N=\frac{1}{24\pi^2}\int\dd\omega\,\dd^2k\;\epsilon^{\mu\nu\rho}\operatorname{Tr}\left[G\partial_\mu G^{-1}\,G\partial_\nu G^{-1}\,G\partial_\rho G^{-1}\right].$$

It can only change if $G$ gets a pole at $\omega=0$ (the gap closes) *or a zero*: $\Sigma(0)\to\infty$, as in a Mott insulator. A simpler route: only $\omega=0$ matters. The **topological Hamiltonian**

$$H_{\text{top}}(\mathbf k)=-G^{-1}(0,\mathbf k)=H_0(\mathbf k)+\Sigma(0,\mathbf k)$$

has the same topological numbers. So the *static* part of the self-energy decides the phase, and the frequency dependence only the weights.

:::exercise Interactions change the topology
$H_0=\sin k_x\sigma_x+\sin k_y\sigma_y+(m+\cos k_x+\cos k_y)\sigma_z$ and $\Sigma(0)=s\,\sigma_z$. Write `chern(m, s, n)` with the link method on an $n\times n$ mesh.

```python starter
import numpy as np

def chern(m, s=0.0, n=20):
    return 0
```

```python solution
import numpy as np

def chern(m, s=0.0, n=20):
    k = 2 * np.pi * np.arange(n) / n
    sx, sy, sz = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    v = np.array([[np.linalg.eigh(np.sin(a) * sx + np.sin(b) * sy + (m + s + np.cos(a) + np.cos(b)) * sz)[1][:, 0] for b in k] for a in k])
    r = lambda x, i, j: np.roll(np.roll(x, -i, 0), -j, 1)
    d = lambda a, b: np.sum(a.conj() * b, -1)
    F = np.angle(d(v, r(v, 1, 0)) * d(r(v, 1, 0), r(v, 1, 1)) * d(r(v, 1, 1), r(v, 0, 1)) * d(r(v, 0, 1), v))
    return int(round(F.sum() / 2 / np.pi))
```

```python tests
check(abs(chern(1.0)) == 1 and chern(1.0) == -chern(-1.0), "two topological phases with opposite sign")
check(chern(2.5) == 0, "trivial for a large mass")
check(chern(2.5, s=-1.0) == chern(1.5), "a static self-energy makes it topological")
```

**Line by line.**

- In the product of four overlaps every eigenvector occurs once as bra and once as ket, so arbitrary phases cancel.
:::

## 36.2 Fractions

In 1982 plateaus appeared at $\nu=\frac13$. There free electrons have no gap at all: a partly filled Landau level is completely degenerate, and only the interaction counts. **Laughlin**:

$$\Psi_{1/m}=\prod_{i<j}(z_i-z_j)^m\,\ee^{-\sum|z_i|^2/4\ell^2},\qquad m\text{ odd}.$$

Electrons keep apart as $|z|^m$: for $m=3$ it's the exact zero-energy state of the interaction that acts only between pairs of relative angular momentum 1. It's incompressible, and its excitations carry charge $\frac em$, seen in shot noise in 1997.

**Composite fermions** (Jain): attach two flux quanta to each electron. The mean field of the attached flux reduces the external field to $B^*=B-2n\Phi_0$. Integer filling $p$ of the new particles gives

$$\nu=\frac{p}{2p\pm1}=\tfrac13,\tfrac25,\tfrac37,\dots,\tfrac23,\tfrac35,\dots$$

At $\nu=\frac12$ $B^*=0$: a Fermi sea, although the field is huge. The fluctuations of the attached gauge field give the composite fermions a singular self-energy, $\Sigma\sim\omega\ln\omega$ for Coulomb and $\omega^{2/3}$ for short-range forces: a marginal or non-Fermi liquid (Halperin, Lee, Read).

:::exercise Jain's fractions
Write `jain(p)` returning ν as `Fraction` for `p` filled levels (negative `p`: field reversed), and `b_eff(nu)` $=\frac{B^*}B=1-2\nu$.

```python starter
from fractions import Fraction as F

def jain(p):
    return F(p, 1)

def b_eff(nu):
    return 1.0
```

```python solution
from fractions import Fraction as F

def jain(p):
    return F(p, 2 * p + 1)

def b_eff(nu):
    return 1 - 2 * nu
```

```python tests
from fractions import Fraction as F
check([jain(p) for p in (1, 2, 3)] == [F(1, 3), F(2, 5), F(3, 7)], "below one half")
check([jain(p) for p in (-2, -3)] == [F(2, 3), F(3, 5)], "above one half: reversed field")
check(all(jain(p) == p * b_eff(jain(p)) for p in (1, 2, 3, -2, -3)), "filling of composite fermions: nu = p B*/B")
```

**Line by line.**

- With $p$ negative the formula $\frac{p}{2p+1}$ gives $\frac{|p|}{2|p|-1}$ by itself.
:::

:::quiz single
Why can't perturbation theory in the Coulomb interaction explain $\nu=\frac13$?
- [ ] The interaction is too weak
- [x] Without interaction the ground state is hugely degenerate, so there's no starting point and no small parameter
- [ ] The magnetic field forbids it
- [ ] Because $m$ is odd
> Kinetic energy is quenched. The only scale is $e^2/\varepsilon\ell$, and every diagram is of the same order.
:::

## 36.3 Anyons and Chern–Simons fields

In two dimensions exchanging particles twice needn't be trivial: one path can wind around the other. Phases $\ee^{\ii\theta}$ with any $\theta$ are allowed. Laughlin quasi-particles have $\theta=\frac\pi m$, observed by interference in 2020. Field theory binds flux to charge with a **Chern–Simons** term

$$\mathcal L=\frac{m}{4\pi}\epsilon^{\mu\nu\lambda}a_\mu\partial_\nu a_\lambda+\frac{e}{2\pi}\epsilon^{\mu\nu\lambda}A_\mu\partial_\nu a_\lambda\ \Rightarrow\ \sigma_{xy}=\frac{1}{m}\frac{e^2}h .$$

More complicated states have an integer matrix $K$ instead of $m$. On a torus the ground state is $m$-fold degenerate ($|\det K|$), with no symmetry behind it: Wen's **topological order**. A gas of free anyons with $\theta=\pi(1-\frac1n)$ expels magnetic fields and is a superconductor in mean field, an idea first proposed for the cuprates. A spin liquid can also break time reversal and become a **chiral** one, a Laughlin state of spins.

:::widget hall
:::

## 36.4 The edge

A Chern–Simons theory isn't gauge invariant at a boundary; the edge must carry a mode that repairs it: a **chiral Luttinger liquid** (module 24, one direction only). For $\nu=\frac1m$ the electron at the edge has $G(\tau)\propto\tau^{-m}$, so tunnelling from a metal shows

$$I\propto V^{m}.$$

Counting: at angular momentum $\Delta L$ above the ground state the number of edge states is the number of partitions of $\Delta L$: 1, 1, 2, 3, 5, 7 … That sequence is a fingerprint that numerics can look for. Conductances are fixed by the bulk integer, whatever happens at the edge.

## 36.5 Gauge fields that emerge

Quantum dimers, spin liquids and slave particles all lead to lattice **gauge theories**: matter coupled to phases (or signs) on links. Two regimes: *confined*, in which fractional particles can't be separated, and *deconfined*, in which they're free. Pure compact U(1) theory in 2+1 dimensions always confines (Polyakov), $Z_2$ doesn't.

**Toric code** (Kitaev): spins ½ on links, stars $A_s=\prod\sigma^x$, plaquettes $B_p=\prod\sigma^z$,

$$H=-\sum_sA_s-\sum_pB_p .$$

All terms commute. The ground state is an equal superposition of closed **loops**, a *condensate of strings*. On a torus it has four ground states that no local measurement distinguishes: a protected memory. Its excitations $e$ and $m$ are bosons with mutual statistics −1, and their bound state is a fermion, made from spins alone. Wen and Levin generalised this: in a suitable **string-net condensate** gauge bosons ("light") and fermions appear together as collective excitations of a system of local bosons.

:::quiz multi
Which are signs of topological order?
- [x] Ground-state degeneracy that depends on the surface (sphere, torus)
- [x] Fractional statistics
- [ ] A local order parameter
- [x] A constant term in the entanglement entropy
> Topological insulators, by contrast, have none of these: they need a symmetry, and their entanglement is short-ranged.
:::

## 36.6 Topological insulators and entanglement

**Topological insulators** have a gap in the bulk and Dirac electrons on the surface as long as time reversal holds. Their $Z_2$ number follows for inversion-symmetric crystals from parities at eight points of the zone; with interactions, from the parities of $H_{\text{top}}$. An alternative in 3D: a term $\frac{\theta e^2}{4\pi^2\hbar}\mathbf E\cdot\mathbf B$ with $\theta=\pi$.

**Entanglement** of a region with boundary length $\ell$:

$$S=\alpha\ell-\gamma+\dots,\qquad\gamma=\ln\mathcal D .$$

γ is universal: $\ln\sqrt m$ for Laughlin states, $\ln2$ for the toric code. In one dimension at criticality $S=\frac c3\ln\ell$.

## This module on one page

- $N$ from $G$; $H_{\text{top}}=H_0+\Sigma(0)$.
- Laughlin $\frac1m$, Jain $\frac p{2p\pm1}$, charge $\frac em$, statistics $\frac\pi m$.
- Chern–Simons → $\sigma_{xy}$, degeneracy, edge $I\propto V^m$.
- Toric code: loops, four ground states, $\gamma=\ln2$.

| Common mistake | Better |
|---|---|
| Topological insulator = topological order | The first needs symmetry, the second long-range entanglement |
| $\Sigma(\omega)$ everywhere needed for topology | Only $\Sigma(0)$, if the gap has no zeros of $G$ |

## Challenge questions

**1.** Why must $m$ be odd in Laughlin's state?

:::answer
Exchanging two electrons gives $(-1)^m$, and fermions need −1. For bosons $m$ is even: $\nu=\frac12$ is predicted for rotating Bose gases and for chiral spin liquids.
:::

**2.** What happens to the topological number when Mott physics makes $\Sigma(0)$ diverge?

:::answer
$G$ gets a zero. $N$ can change without closing the gap and without edge states: zeros of $G$ replace poles. So $N$ and the Hall conductance can differ in strongly correlated insulators, a current subject of debate.
:::

## Plan your project: a fractional liquid and a loop liquid

(a) Diagonalise the $V_1$ interaction for up to 6 electrons in the lowest Landau level on a disc: find Laughlin's state at $L=\frac{3N(N-1)}2$, count the edge states, and look at the density. (b) Compute the entanglement entropy of blocks in the toric code from its stabilisers.

**Plan before you code.** (a) a pair with total angular momentum $M$ and relative one has amplitudes $\propto\sqrt{m_1!m_2!}\left[\binom{M-1}{m_1-1}-\binom{M-1}{m_1}\right]$. (b) for a stabiliser state $S_A=(|A|-\text{number of independent stabilisers inside }A)\ln2$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from math import comb, factorial
from itertools import combinations

def states(N, L, lo=0):                                         # sets of N different angular momenta with sum L
    if N == 1: return [(L,)] if L >= lo else []
    return [(m,) + r for m in range(lo, L // N + 1) for r in states(N - 1, L - m, m + 1)]
def amp(a, b):                                                  # pair amplitude with relative angular momentum 1
    M = a + b; c = (comb(M - 1, a - 1) if a else 0) - comb(M - 1, a)
    return np.sqrt(2.0 * factorial(a) * factorial(b) / factorial(M - 1)) / 2 ** (M / 2) * c
def hamiltonian(N, L):
    S = states(N, L); ix = {s: i for i, s in enumerate(S)}; H = np.zeros((len(S), len(S)))
    for s, i in ix.items():
        for p, q in combinations(range(N), 2):
            a, b = s[p], s[q]; rest = [x for k, x in enumerate(s) if k not in (p, q)]; sg = (-1) ** (p + q - 1)
            for c in range((a + b + 1) // 2):
                d = a + b - c
                if c in rest or d in rest or c == d: continue
                t = tuple(sorted(rest + [c, d])); sg2 = (-1) ** (t.index(c) + t.index(d) - 1)
                H[ix[t], i] += sg * sg2 * amp(a, b) * amp(c, d)
    return S, H
print("lowest energies of the V1 interaction (one pair in contact = 1)")
for N in (3, 4):
    L0 = 3 * N * (N - 1) // 2; print(f"   {N} electrons:  " + "   ".join(f"L={L}: {np.linalg.eigvalsh(hamiltonian(N, L)[1])[0]:.4f}" for L in range(L0 - 3, L0 + 2)) + f"    Laughlin at L = {L0}")
N = 5; L0 = 30; cnt = []
for k in range(6): cnt.append(int(np.sum(np.linalg.eigvalsh(hamiltonian(N, L0 + k)[1]) < 1e-9)))
print(f"   edge of 5 electrons: number of zero-energy states at L0 + 0, 1, ... 5: {cnt}  (partitions: 1 1 2 3 5 7)")
S, H = hamiltonian(6, 45); e, v = np.linalg.eigh(H); occ = np.zeros(max(max(s) for s in S) + 1)
for s, x in zip(S, v[:, 0] ** 2): occ[list(s)] += x
rho = lambda r: sum(n * (r * r / 2) ** m * np.exp(-r * r / 2) / factorial(m) for m, n in enumerate(occ))
print(f"   6 electrons: {len(S)} states, ground state {abs(e[0]):.0e}, gap {e[1]:.3f}\n   filling 2 pi l^2 n(r) at r = 0, 1, 2, 3, 4, 5, 7:", np.round([rho(r) for r in (0, 1, 2, 3, 4, 5, 7)], 3))

Lx = 10                                                         # toric code on a 10 x 10 torus: links (x, y, direction)
E = {(x, y, d): 2 * (Lx * y + x) + d for x in range(Lx) for y in range(Lx) for d in (0, 1)}; e_ = lambda x, y, d: E[(x % Lx, y % Lx, d)]
star = [[e_(x, y, 0), e_(x - 1, y, 0), e_(x, y, 1), e_(x, y - 1, 1)] for x in range(Lx) for y in range(Lx)]
plaq = [[e_(x, y, 0), e_(x, y + 1, 0), e_(x, y, 1), e_(x + 1, y, 1)] for x in range(Lx) for y in range(Lx)]
def rank(rows):
    piv = {}
    for r in rows:
        while r:
            h = r.bit_length()
            if h in piv: r ^= piv[h]
            else: piv[h] = r; break
    return len(piv)
bits = lambda g, keep: sum(1 << i for i in g if i in keep)
allq = set(range(2 * Lx * Lx)); R = [rank([bits(g, allq) for g in fam]) for fam in (star, plaq)]
print(f"\ntoric code, 10 x 10 torus: {2*Lx*Lx} spins, {sum(R)} independent conditions -> {2**(2*Lx*Lx-sum(R))} ground states")
def entropy(A):                                                 # number of independent stabilisers inside A = total rank - rank outside A
    out = allq - A; inside = sum(r - rank([bits(g, out) for g in fam]) for r, fam in zip(R, (star, plaq))); return len(A) - inside
print("   block of n x n plaquettes: entropy / ln 2")
for m in (1, 2, 3, 4, 5):
    A = {i for x in range(m) for y in range(m) for i in plaq[x * Lx + y]}; print(f"   n = {m}: {entropy(A):3d}   = {4*m} - 1")
```

The program prints:

```text
lowest energies of the V1 interaction (one pair in contact = 1)
   3 electrons:  L=6: 0.5625   L=7: 0.5625   L=8: 0.5625   L=9: -0.0000   L=10: -0.0000    Laughlin at L = 9
   4 electrons:  L=15: 0.4568   L=16: 0.4568   L=17: 0.4568   L=18: -0.0000   L=19: 0.0000    Laughlin at L = 18
   edge of 5 electrons: number of zero-energy states at L0 + 0, 1, ... 5: [1, 1, 2, 3, 5, 7]  (partitions: 1 1 2 3 5 7)
   6 electrons: 1206 states, ground state 8e-16, gap 0.413
   filling 2 pi l^2 n(r) at r = 0, 1, 2, 3, 4, 5, 7: [0.343 0.324 0.296 0.344 0.463 0.332 0.005]

toric code, 10 x 10 torus: 200 spins, 198 independent conditions -> 4 ground states
   block of n x n plaquettes: entropy / ln 2
   n = 1:   3   = 4 - 1
   n = 2:   7   = 8 - 1
   n = 3:  11   = 12 - 1
   n = 4:  15   = 16 - 1
   n = 5:  19   = 20 - 1
```

**Line by line.**

- With only $V_1$, energies are zero exactly when no two electrons ever have relative angular momentum 1. The first $L$ where this is possible is Laughlin's. At smaller $L$ the energy is finite: the liquid can't be compressed.
- The zero-energy states above it are ripples of the edge. Their number follows the partitions: a chiral boson, as Wen predicted. (With $N$ electrons only partitions into at most $N$ parts occur, so the match ends at $\Delta L=N$.)
- The density settles near $\frac13$ inside, with a bump near the edge.
- For the toric code no wave function is needed. The rank over the numbers 0 and 1 counts independent conditions. Two are missing for the torus: four ground states.
- The entropy is the length of the boundary *minus one*, for every size. This constant, $\gamma=\ln2$, is the mark of topological order.
:::

**Going further.** Add a string tension $-h\sum\sigma^z$ and find where the loops stop condensing.

## The research frontier

Fractional Chern insulators without magnetic field were found in twisted MoTe₂ and in graphene multilayers in 2023. Quantum processors prepare toric-code states and braid their excitations. Non-abelian anyons at $\nu=\frac52$ remain a goal for protected computing.

**Read next.** Return to [module 34](34-which-self-energy.html) with your own problem.

## Sixteen books, one chapter

:::merge
all: Beyond broken symmetry there are phases labelled by topology, seen in edges, statistics, degeneracy and entanglement.
wen 1:36.5; 6:36.5; 7:36.2,36.3,36.4; 8:36.5,36.6; 10:36.5 | created the subject; the book leads from quantum Hall states to string condensation.
fradkin 9:36.5; 10:36.3; 11:36.3; 12:36.1; 13:36.2; 14:36.3; 15:36.4; 16:36.6; 17:36.6 | is the most complete textbook account, nine chapters long.
altland 9:36.1 | introduces topology in field theory with many worked examples.
differ: Signs of the Chern–Simons level and of K. Compare the Hall conductance to fix them.
:::

**Further reading on this topic**

:::books
wen | Chapters 7 to 10 | Topological order from its inventor
fradkin | Chapters 9 to 17 | Systematic
:::
