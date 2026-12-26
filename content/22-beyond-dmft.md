---
title: "Beyond DMFT: Clusters, Vertices and the Pseudogap"
part: Part IV · Strong Correlation
focus: ★★ Important
time: 7 h
summary: Momentum returns to the self-energy. What a local theory misses; cluster extensions in momentum and real space; cluster perturbation theory; GW + DMFT; diagrammatic extensions with local vertices (dual fermions, DΓA); the pseudogap, arcs and zeros of G; and how methods are checked against each other. Project - the one-dimensional Hubbard model with cluster perturbation theory against the exact gap.
tag: Scenario 13. Strong *and* short-range correlation in space: Σ(k, ω) with structure.
first: 1,2,4,5
---

Two dimensions are the hard case. Neighbouring spins form singlets, correlation lengths grow on cooling, and the self-energy near $(\pi,0)$ differs from that near $(\frac\pi2,\frac\pi2)$. Single-site DMFT averages all this away. Two families of methods bring it back.

:::start
plain: Studying one house told you much about the town, but nothing about how neighbours talk over the fence. So study a block of four houses instead. Or keep the single house and add the conversations afterwards by a formula.
can: build a cluster self-energy and use it for a lattice
can: say what each extension of DMFT is good for
can: describe the pseudogap with a self-energy
words: cluster DMFT, dynamical cluster approximation, cluster perturbation theory, dual fermion, pseudogap, Fermi arc, Luttinger surface, GW+DMFT
:::

## 22.1 What is missing

| | |
|---|---|
| **Scenario** | low dimension, short-range order, $d$-wave pairing, long-range forces with strong local ones |
| **Family 1** | solve a *cluster* of $N_c$ sites in a bath: $\Sigma(\mathbf K,\omega)$ on $N_c$ momenta |
| **Family 2** | take the local *vertex* of the impurity, and sum ladders or parquets with it |
| **Family 3** | non-local $\Sigma$ from GW, local part from DMFT |

In $1/d$ language: the first correction is of relative order $1/z$, but near a second-order transition fluctuations of all lengths matter.

## 22.2 Clusters

- **Dynamical cluster approximation (DCA)**: divide the zone into $N_c$ patches and take $\Sigma$ constant in each. Periodic cluster.
- **Cellular DMFT**: a block in real space with an open boundary. Breaks translation symmetry, which must be restored afterwards.
- **Cluster perturbation theory (CPT)**: no bath at all. Solve an isolated cluster exactly and treat hopping between clusters to first order: $\hat G^{-1}(\tilde{\mathbf k},\omega)=\hat G_c^{-1}(\omega)-\hat T(\tilde{\mathbf k})$. Exact for $U=0$, for $t=0$ and for $N_c\to\infty$. $N_c=1$ is Hubbard I.

With $N_c=4$ one already gets $d$-wave superconductivity next to an antiferromagnet. Cost and, for quantum Monte Carlo, the sign problem grow quickly with $N_c$.

:::exercise Cluster perturbation theory for two sites
For the half-filled chain with clusters of two sites: the exact cluster function in the bonding/antibonding basis is $g_{b,a}=\frac{1}{\omega\pm t-\frac{U^2/4}{\omega\mp3t}}$. Write `cpt2(k, w, U)` for $G(k,\omega)$: go to site basis, invert $\hat G_c^{-1}-\hat T$ with $T_{12}=-t\,\ee^{-2\ii k}$, $T_{21}=-t\,\ee^{2\ii k}$, then $G(k)=\frac12\sum_{ab}\ee^{-\ii k(a-b)}G_{ab}$.

```python starter
import numpy as np

def cpt2(k, w, U, t=1.0):
    return 1 / (w + 2 * t * np.cos(k) - U**2 / 4 / w)
```

```python solution
import numpy as np

def cpt2(k, w, U, t=1.0):
    gb = 1 / (w + t - U**2 / 4 / (w - 3 * t))
    ga = 1 / (w - t - U**2 / 4 / (w + 3 * t))
    Gc = 0.5 * np.array([[gb + ga, gb - ga], [gb - ga, gb + ga]])
    T = np.array([[0, -t * np.exp(-2j * k)], [-t * np.exp(2j * k), 0]])
    G = np.linalg.inv(np.linalg.inv(Gc) - T)
    v = np.exp(-1j * k * np.arange(2))
    return (v @ G @ v.conj()) / 2
```

```python tests
import numpy as np
w = 0.3 + 0.1j
check_close(cpt2(0.7, w, 0.0), 1 / (w + 2 * np.cos(0.7)), "U = 0: the exact band", tol=1e-10)
x = np.linspace(-12, 12, 4801) + 0.02j
A = np.array([-cpt2(np.pi / 2, z, 6.0).imag / np.pi for z in x])
check_close(np.sum(A) * 0.005, 1, "area 1", tol=0.01)
hub = 1 / (1 + 0.1j + 2 * np.cos(0.5) - 9 / (1 + 0.1j))
check(abs(cpt2(0.5, 1 + 0.1j, 6.0) - hub) > 0.005, "two sites know more than one: not Hubbard I")
check(A[2400] < 0.02, "a gap at k = pi/2, where Hubbard-I and exact agree on an insulator")
check(np.all(A > -1e-9), "causal")
```

**Line by line.**

- The phase of $T$ connects site 2 of one cluster with site 1 of the next. Its sign must fit the definition of the Fourier sum, and the test with $U=0$ checks it.
- The method is causal because $\hat T$ is Hermitian and independent of $\omega$.
:::

:::quiz single
A four-site cluster in DMFT opens a pseudogap that single-site DMFT misses. Its origin is
- [ ] the finite size alone
- [x] short-range singlet formation between neighbours
- [ ] phonons
- [ ] charge order
> Neighbouring spins bind into singlets, and removing an electron must break one.
:::

## 22.3 Vertices from the impurity

The impurity's two-particle vertex $\Gamma_{\rm loc}(\omega,\omega',\nu)$ contains all strong local physics. Assume that *it* (not $\Sigma$) is local, and build non-local ladders:

$$\Sigma(\mathbf k,\omega)=\Sigma_{\rm loc}+\sum\Gamma_{\rm loc}\cdot GG\cdot[\text{ladder}]\cdot G .$$

**DΓA**, **dual fermions**, **TRILEX/DMF²RG** differ in how they do it. They cover long wavelengths, give Mermin–Wagner behaviour and critical exponents, and a pseudogap in the weak-coupling 2D Hubbard model in agreement with numerically exact diagrammatic Monte Carlo.

**GW + DMFT**: $\Sigma=\Sigma^{GW}_{\rm nonlocal}+\Sigma^{\rm imp}_{\rm local}$ with a dynamic $U(\omega)$. No double counting problem in principle, because both parts are diagrams of the same functional $\Psi[G,W]$.

:::quiz single
Which method would you choose for critical fluctuations with a correlation length of 50 lattice constants?
- [ ] GW
- [ ] Hubbard I
- [x] Dual fermions or DΓA
- [ ] DCA with 4 sites
> A cluster describes correlations up to its own size. Ladder extensions work in momentum space and cover arbitrarily long distances.
:::

## 22.4 The pseudogap

In underdoped cuprates below $T^*$ the density of states near $(\pi,0)$ is suppressed, while near $(\frac\pi2,\frac\pi2)$ quasiparticles remain: **Fermi arcs**. A phenomenological self-energy with a pole describes it (Yang, Rice, Zhang):

$$\Sigma(\mathbf k,\omega)=\frac{\Delta_{\mathbf k}^2}{\omega+\xi^0_{\mathbf k}},\qquad\Delta_{\mathbf k}=\frac{\Delta_0}2(\cos k_x-\cos k_y),\quad\xi^0_{\mathbf k}=-2t(\cos k_x+\cos k_y).$$

At $\omega=0$ on the line $\xi^0=0$, $G=0$: a **Luttinger surface** of zeros. The visible Fermi surface consists of small pockets whose back side is so weak that only an arc is seen. Numerics (cluster DMFT, diagrammatic Monte Carlo) indeed find a pole-like $\Sigma$ at the antinode.

:::exercise Arcs from zeros
With $t=1$, $t'=-0.3$, $\epsilon=-2t(c_x+c_y)-4t'c_xc_y-\mu$, $\mu=-1$. Write `arc(D0, eta)` that returns the spectral weight $A(\mathbf k,0)$ maximised along the diagonal cut $(x,x)$ and along the edge cut $(\pi,y)$.

```python starter
import numpy as np

def arc(D0, eta=0.05):
    return 1.0, 1.0
```

```python solution
import numpy as np

def arc(D0, eta=0.05):
    def A(kx, ky):
        cx, cy = np.cos(kx), np.cos(ky)
        eps = -2 * (cx + cy) + 1.2 * cx * cy + 1.0
        D = D0 / 2 * (cx - cy)
        w = 1j * eta
        return -(1 / (w - eps - D**2 / (w - 2 * (cx + cy)))).imag / np.pi
    x = np.linspace(0, np.pi, 2001)
    return A(x, x).max(), A(np.pi, x).max()
```

```python tests
n0, a0 = arc(0.0); n1, a1 = arc(1.0)
check_close(n0, a0, "without gap both directions have a full peak", tol=0.3)
check_close(n1, n0, "the node is untouched", tol=1e-6)
check(a1 < 0.2 * a0, "the antinode has lost its weight")
```

**Line by line.**

- $\Delta_{\mathbf k}=0$ on the diagonal, so the node never notices the pole.
- At the edge the pole of $\Sigma$ lies close to $\omega=0$ and pushes the band away from the Fermi level.
:::

## 22.5 Cross-checks

For the 2D Hubbard model at $U=8t$ and 1/8 doping independent methods (density-matrix renormalisation, auxiliary-field Monte Carlo, embedding, infinite tensor networks) agree on stripes as ground state, and differ in energy by less than $0.01t$. At high and intermediate temperature diagrammatic Monte Carlo, DCA and determinantal Monte Carlo agree on the self-energy. That's how one knows that approximate self-energies can be trusted, and where.

:::quiz multi
In a cluster calculation with open boundaries ($N_c=8$) you find a gap. What checks are sensible?
- [x] Change $N_c$ and the shape of the cluster
- [x] Look at $U=0$: is it a finite-size level spacing?
- [ ] Reduce $\eta$ until spikes appear
- [x] Compare with known limits, such as the Bethe ansatz in 1D
> A spiky spectrum only shows the discrete levels again.
:::

## This module on one page

- Single-site DMFT lacks $\mathbf k$ dependence. Corrections: clusters (short range, strong), vertices (long range), GW (long-range force).
- CPT: $\hat G^{-1}=\hat G_c^{-1}-\hat T(\tilde k)$.
- Pseudogap: $\Sigma=\Delta_k^2/(\omega+\xi^0_k)$, arcs, zeros of $G$.
- Benchmarks decide.

| Common mistake | Better |
|---|---|
| Averaging $\Sigma$ of a cluster near a Mott state | Interpolate the cumulant $(\omega+\mu-\Sigma)^{-1}$ or $G$ instead |
| Trusting one cluster shape | Try several |

## Challenge questions

**1.** Why is it dangerous to interpolate $\Sigma$ in momentum near a Mott insulator?

:::answer
$\Sigma$ has poles, and averages of poles at different energies create spurious states in the gap. The cumulant $M=(\omega+\mu-\Sigma)^{-1}$ is small and smooth where $\Sigma$ diverges, and short-ranged in the insulator. So interpolating $M$ is safe there, and interpolating $\Sigma$ in a weakly correlated metal.
:::

**2.** What does a two-site cluster contain that a single site doesn't?

:::answer
The singlet: two spins bound by $J=4t^2/U$. So it has a spin gap, entropy that vanishes without a Kondo effect, and it opens the Mott gap in one dimension at any $U$ in a natural way. The Mott transition changes: the insulator has *low* entropy, and the line $U_c(T)$ bends the other way.
:::

## Plan your project: a chain made of clusters

Compute the gap of the half-filled 1D Hubbard model with CPT for clusters of 1, 2, 4 and 6 sites at $U=2,4,8$ and compare with the exact (Lieb–Wu) gap. For $U=8$ look at $A(k=0,\omega)$: spinon and holon branches.

**Plan before you code.** Cluster $G_{ab}(\omega)$ from full diagonalisation in the sectors $N\pm1$. The gap: scan $\tilde k$ and look for the lowest zero of $\det(\hat G_c^{-1}-\hat T)$, or simply the edge of $A$. Exact gap: $\frac{16t^2}{U}\int_1^\infty\frac{\sqrt{y^2-1}}{\sinh(2\pi yt/U)}\dd y$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations

def cluster(L, U):
    """Poles e and residue vectors R[a, n] of the cluster Green's function, half filling, energies from mu = U/2."""
    n = L // 2
    if L == 1:                                                       # the atom
        return np.array([-U / 2, U / 2]), np.array([[np.sqrt(0.5), np.sqrt(0.5)]])
    B = {m: [sum(1 << i for i in c) for c in combinations(range(L), m)] for m in (n - 1, n, n + 1)}
    I = {m: {s: k for k, s in enumerate(B[m])} for m in B}
    def hop(m):
        T = np.zeros((len(B[m]),) * 2)
        for k, s in enumerate(B[m]):
            for i in range(L - 1):
                if (s >> i & 1) != (s >> (i + 1) & 1):
                    T[I[m][s ^ (3 << i)], k] = -1.0                  # neighbours in an open chain: no sign
        return T
    def ham(a, b):
        d = np.array([[bin(x & y).count("1") for y in B[b]] for x in B[a]], float).ravel()
        return np.kron(hop(a), np.eye(len(B[b]))) + np.kron(np.eye(len(B[a])), hop(b)) + U * np.diag(d)
    e, v = np.linalg.eigh(ham(n, n)); g, e0 = v[:, 0], e[0]
    par = lambda s, j: 1 - 2 * (bin(s & ((1 << j) - 1)).count("1") % 2)
    poles, res = [], []
    for m in (n + 1, n - 1):
        em, vm = np.linalg.eigh(ham(m, n))
        R = np.zeros((L, len(em)))
        for j in range(L):
            C = np.zeros((len(B[m]), len(B[n])))
            for k, s in enumerate(B[n]):
                if (s >> j & 1) == (m == n - 1):
                    C[I[m][s ^ (1 << j)], k] = par(s, j)
            R[j] = vm.T @ (C @ g.reshape(len(B[n]), -1)).ravel()
        poles.append((em - e0 - U / 2) if m == n + 1 else (e0 - em - U / 2)); res.append(R)
    e, R = np.concatenate(poles), np.concatenate(res, axis=1)
    keep = (R**2).sum(0) > 1e-10
    return e[keep], R[:, keep]

def bands(L, e, R, k):
    """CPT is a matrix problem: G = R (w - Lambda)^-1 R^+, with Lambda = diag(e) + R^+ T R."""
    T = np.zeros((L, L), complex)
    T[0, L - 1] += -np.exp(-1j * k * L); T[L - 1, 0] += -np.exp(1j * k * L)
    x, v = np.linalg.eigh(np.diag(e) + R.T @ T @ R)
    amp = np.exp(-1j * k * np.arange(L)) @ R @ v / np.sqrt(L)
    return x, abs(amp) ** 2

def exact_gap(U):
    y = 1 + (np.arange(400000) + 0.5) * 1e-4 * U / 4
    a = np.minimum(2 * np.pi * y / U, 600)
    return 16 / U * np.sum(np.sqrt(y * y - 1) / np.sinh(a)) * 1e-4 * U / 4

print("charge gap of the Hubbard chain")
print("  U    L = 1 (Hubbard I)   L = 2     L = 4     L = 6     exact")
keepU = {}
for U in (2.0, 4.0, 8.0):
    row = []
    for L in (1, 2, 4, 6):
        e, R = cluster(L, U); keepU[U, L] = (e, R)
        ks = np.linspace(0, np.pi, 41 if L == 6 else 81)
        edge = min((lambda q: q[q > 0].min())(bands(L, e, R, k)[0]) for k in ks)
        row.append(2 * edge)
    print(f"{U:4.0f}      {row[0]:7.4f}         {row[1]:7.4f}   {row[2]:7.4f}   {row[3]:7.4f}   {exact_gap(U):7.4f}")
print("\nU = 8, L = 6: strongest removal peaks at k = 0 (energy from mu, weight)")
x, a = bands(6, *keepU[8.0, 6], 0.0)
o = [i for i in np.argsort(-a) if x[i] < 0][:4]
for i in sorted(o, key=lambda i: x[i]): print(f"   {x[i]:7.3f}   {a[i]:.3f}")
print("   total weight", round(a.sum(), 6), ", occupied", round(a[x < 0].sum(), 4))
```

The program prints:

```text
charge gap of the Hubbard chain
  U    L = 1 (Hubbard I)   L = 2     L = 4     L = 6     exact
   2       0.8284          0.6056    0.5104    0.4566    0.1728
   4       2.4721          2.0000    1.7798    1.6691    1.2867
   8       6.2462          5.5440    5.1959    5.0448    4.6795

U = 8, L = 6: strongest removal peaks at k = 0 (energy from mu, weight)
    -4.761   0.005
    -4.584   0.438
    -3.718   0.129
    -3.233   0.202
   total weight 1.0 , occupied 0.7796
```

**Line by line.**

- `cluster` finds all addition and removal states of the open cluster exactly.
- Writing the cluster function as $R\frac{1}{\omega-e}R^T$ turns CPT into one Hermitian eigenvalue problem. So poles are real, weights positive and the sum rule exact.
- Hubbard I ($L=1$) has a gap that is too large at every $U$. Clusters approach the exact gap from above, faster for large $U$, where correlations are short.
- At small $U$ the exact gap is exponentially small and the correlation length long: that's hard for any cluster.
- At $k=0$ the removal spectrum has *two* main peaks instead of one band: a hole decays into a spinon and a holon with different velocities (module 24). No local self-energy can do this.
:::

**Going further.** Do CPT for the 2D model with 2 × 3 clusters away from half filling and look for arcs.

## The research frontier

Fluctuation diagnostics asks which channel (spin, charge, pairing) produces a given $\Sigma$, and finds spin fluctuations behind the pseudogap of the Hubbard model. Tensor-train compression makes full parquet DΓA calculations at low temperature possible.

**Read next.** Module 23: simple and analytic views of strong correlation.

## Sixteen books, one chapter

:::merge
all: A momentum-dependent self-energy needs clusters or vertices beyond the single site.
martin 17:22.1,22.2; 21:22.3; 20:22.5 | treats clusters and the combination of GW with DMFT.
stefanucci 14:22.3 | gives the general vertex equations.
coleman 18:22.4 | discusses strange and topological phases near Mott physics.
altland 6:22.3 | explains why fluctuations of all lengths matter near a critical point.
agd 4:22.3 | provides the vertex equations that all these methods use.
differ: Cluster momenta K, superlattice momenta k̃; the vertex F is full or irreducible, depending on the author.
:::

**Further reading on this topic**

:::books
rohringer | Methods and applications | Diagrammatic extensions of DMFT
leblanc | Tables | Benchmark numbers for your own code
:::
