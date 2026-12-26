---
title: "Quantum Magnets: Spin Path Integrals and Spin Liquids"
part: Part VIII · Magnets and Topological Matter
focus: ★★ Important
time: 7 h
summary: What's left when electrons can't move. Superexchange and the Heisenberg model; exact statements, from Marshall's sign to Haldane's gap; spin waves and the loss of order in low dimensions; the spin path integral with its Berry phase and the sigma model; Schwinger bosons and large N, where a constraint acts as a self-energy; and spin liquids. Project - Haldane's gap and Schwinger bosons on the square lattice.
tag: Freeze the charges, and the spins still have a life of their own. Whether they order depends on dimension, spin and geometry.
first: 1,2,3
---

For large $U$ and one electron per site the self-energy of module 23 diverges and charges are locked. The low-energy problem is one of spins. Its natural particles are magnons and, in some cases, spinons.

:::start
plain: Cars in a full parking garage can't move, but every driver can still turn the headlights up or down. Neighbours prefer opposite settings. In a row this is harder than it sounds: the pattern keeps slipping, and quantum mechanics makes it slip even at absolute zero.
can: derive the Heisenberg model and know its exact results
can: calculate spin waves and the ordered moment
can: explain why spin 1 chains have a gap and spin ½ chains don't
words: Heisenberg model, superexchange, spin wave, Mermin–Wagner theorem, spin coherent state, nonlinear sigma model, Haldane gap, Schwinger boson, large-N expansion, spinon, spin liquid, valence bond
:::

## 35.1 From electrons to spins

Second-order perturbation theory in the hopping (module 1, the dimer) gives

$$H=J\sum_{\langle ij\rangle}\left(\mathbf S_i\cdot\mathbf S_j-\tfrac14n_in_j\right),\qquad J=\frac{4t^2}U .$$

Direct exchange between orthogonal orbitals has the opposite sign and favours ferromagnets (Hund). With holes one gets the $t$–$J$ model of [module 23](23-atomic-limit.html).

Spins aren't bosons or fermions. Three ways to represent them:

| Representation | Formula | Constraint |
|---|---|---|
| Holstein–Primakoff | $S^z=S-b^\dagger b$, $S^+=\sqrt{2S-b^\dagger b}\,b$ | $b^\dagger b\le2S$ |
| Schwinger bosons | $S^+=a^\dagger b$, $S^z=\frac12(a^\dagger a-b^\dagger b)$ | $a^\dagger a+b^\dagger b=2S$ |
| Abrikosov fermions | $\mathbf S=\frac12f^\dagger_\alpha\boldsymbol\sigma_{\alpha\beta}f_\beta$ | one fermion per site |

The first is for ordered states, the other two for disordered ones. No Wick theorem holds for spins themselves, but it holds for these particles once the constraint is treated on average.

## 35.2 What is known exactly

- **Marshall**: on a bipartite lattice the ground state of the antiferromagnet is a singlet and unique for finite equal sublattices. After rotating one sublattice all amplitudes are positive: no sign problem.
- **Lieb**: the half-filled repulsive Hubbard model on a bipartite lattice has total spin $\frac12|N_A-N_B|$.
- **Nagaoka**: one hole at $U=\infty$ makes the ground state ferromagnetic.
- **Bethe**: the spin-½ chain has $E/N=\frac14-\ln2$, no gap, no order; its excitations come in pairs of **spinons** (module 24).
- **Lieb–Schultz–Mattis**: a chain with half-integer spin per cell is gapless or breaks a symmetry.
- **Haldane** (1983): integer-spin chains have a **gap**, 0.4105 $J$ for $S=1$.

**Parent Hamiltonians**: start from a wave function and find an $H$ for which it's exact. Two neighbouring spins 1 in a chain of **valence bonds** can't have total spin 2, so the projector on spin 2 annihilates the AKLT state:

$$H_{\text{AKLT}}=\sum_i\left[\mathbf S_i\cdot\mathbf S_{i+1}+\tfrac13(\mathbf S_i\cdot\mathbf S_{i+1})^2\right],\qquad E=-\tfrac23\text{ per bond}.$$

It has free spins ½ at its ends: a first example of a symmetry-protected topological state.

:::exercise The AKLT bond
For two spins 1 write `bond()` returning the sorted distinct eigenvalues of $\mathbf S_1\cdot\mathbf S_2+\frac13(\mathbf S_1\cdot\mathbf S_2)^2$, and `ends(L)`: the number of ground states of an open chain of `L` sites.

```python starter
import numpy as np

def bond():
    return [0.0]

def ends(L):
    return 1
```

```python solution
import numpy as np

s2 = np.sqrt(2)
Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / s2
Sy = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / s2
Sz = np.diag([1, 0, -1.0])
D = sum(np.kron(a, a) for a in (Sx, Sy, Sz)).real
h = D + D @ D / 3

def bond():
    return sorted(set(np.round(np.linalg.eigvalsh(h), 9)))

def ends(L):
    H = sum(np.kron(np.kron(np.eye(3**i), h), np.eye(3 ** (L - 2 - i))) for i in range(L - 1))
    e = np.linalg.eigvalsh(H)
    return int(np.sum(e < e[0] + 1e-8))
```

```python tests
check_close(bond(), [-2 / 3, 4 / 3], "spin 0 and 1 equal, spin 2 higher: 2 P_2 - 2/3")
check(ends(3) == 4 and ends(5) == 4, "four ground states: a free spin 1/2 at each end")
```

**Line by line.**

- `D` has the values −2, −1, 1 for total spin 0, 1, 2. The square is chosen so that the first two coincide.
:::

:::quiz single
Which of these chains has an energy gap above its ground state?
- [ ] Heisenberg, spin ½
- [x] Heisenberg, spin 1
- [ ] Heisenberg, spin 3/2
- [ ] A chain of free electrons
> Haldane: integer spins have a gap. The difference is a topological Berry phase, section 35.4.
:::

## 35.3 Spin waves, and how order dies

Expand around the Néel state for large $S$. Two bosons per cell, mixed like in Bogoliubov's theory (module 30):

$$\omega_{\mathbf k}=zJS\sqrt{1-\gamma_{\mathbf k}^2},\qquad\gamma_{\mathbf k}=\tfrac1z\sum_{\boldsymbol\delta}\ee^{\ii\mathbf k\cdot\boldsymbol\delta},\qquad m=S-\frac1N\sum_{\mathbf k}\left[\frac{1}{2\sqrt{1-\gamma_{\mathbf k}^2}}-\frac12\right].$$

Square lattice, $S=\frac12$: $m=0.303$, only 61 % of the classical moment, in agreement with Monte Carlo (0.307). In one dimension the integral diverges: no order even at $T=0$.

**Mermin–Wagner**: thermal spin waves reduce the moment by $T\int\frac{\dd^dk}{k^2}$, divergent for $d\le2$. A continuous symmetry isn't broken at $T>0$ in one or two dimensions. Interactions between magnons give them a self-energy $\sim\frac1S$: small in 3D, and at $T>0$ a lifetime.

:::exercise The ordered moment
Write `moment(S, L)` for the square lattice with an $L\times L$ mesh shifted away from $\mathbf k=0$ (offsets ½).

```python starter
import numpy as np

def moment(S, L=400):
    return S
```

```python solution
import numpy as np

def moment(S, L=400):
    k = 2 * np.pi * (np.arange(L) + 0.5) / L
    g = (np.cos(k)[:, None] + np.cos(k)) / 2
    return S - np.mean(0.5 / np.sqrt(1 - g**2) - 0.5)
```

```python tests
check_close(moment(0.5), 0.3034, "spin 1/2: 0.303", tol=0.002)
check_close(moment(1.0), 0.8034, "spin 1: a much smaller loss, relatively", tol=0.002)
```

**Line by line.**

- The integrand has a $\frac1k$ singularity, harmless in 2D. The error of the mesh falls as $\frac1L$.
:::

:::widget sigmamodel
:::

## 35.4 The spin path integral

**Coherent states** $\ket{\mathbf n}$ point along $\mathbf n$. The path integral over $\mathbf n(\tau)$ has a phase with no classical analogue, the Berry phase $S$ times the solid angle swept:

$$\mathcal S=-\ii S\sum_j\omega[\mathbf n_j]+\int_0^\beta\dd\tau\,H(S\mathbf n).$$

For the antiferromagnet write $\mathbf n_j=(-1)^j\boldsymbol\Omega+$ small and integrate out the small part. In the continuum the **nonlinear sigma model** remains:

$$\mathcal S=\frac{1}{2g}\int\dd^dx\,\dd\tau\left[\frac1c(\partial_\tau\boldsymbol\Omega)^2+c(\nabla\boldsymbol\Omega)^2\right]+\ii\theta Q,\qquad\theta=2\pi S\ \text{(chain)},\quad g\approx\frac2S .$$

$Q$ is an integer: how often $\boldsymbol\Omega$ wraps the sphere. For integer $S$ $\ee^{\ii\theta Q}=1$: an ordinary classical magnet in two dimensions, disordered, with gap $\sim\ee^{-\pi S}$. For half-integer $S$ configurations with odd $Q$ get a minus sign, and the gap closes. That's Haldane's argument.

**Weak coupling**: $\frac{\dd g}{\dd l}=-(d-1)g+\frac{g^2}{2\pi}$ (for three components, up to normalisation). In $d=1$ $g$ always grows: disorder. In $d=2$ there's a critical $g_c$: Néel order for small $g$, a quantum paramagnet for large. The square-lattice spin-½ magnet lies on the ordered side, and at $T>0$

$$\xi\propto\exp\left(\frac{2\pi\rho_s}T\right),\qquad\rho_s\approx0.18J ,$$

as neutrons found in La₂CuO₄.

:::quiz single
Why does the $\theta$ term not show up in spin-wave theory?
- [ ] It's small
- [x] It's a whole number times $2\pi S$ for every smooth configuration, so no small fluctuation changes it
- [ ] Spin waves have no phase
- [ ] It cancels between sublattices in every dimension
> Topological terms are invisible to perturbation theory. In two dimensions it does cancel for smooth configurations.
:::

## 35.5 Large N: a constraint as a self-energy

Write bonds with Schwinger bosons, $\mathbf S_i\cdot\mathbf S_j=S^2-\frac12A_{ij}^\dagger A_{ij}$, $A_{ij}=a_ib_j-b_ia_j$. Decouple $A$ (Hubbard–Stratonovich, module 29) and enforce the constraint with a field $\lambda$. If the spin had $N$ flavours instead of 2, the saddle point would be exact for $N\to\infty$ and corrections go as $\frac1N$. The bosons get the static self-energy matrix

$$\Sigma=\begin{pmatrix}\lambda&-Q\gamma_{\mathbf k}\\-Q\gamma_{\mathbf k}&\lambda\end{pmatrix},\qquad\omega_{\mathbf k}=\sqrt{\lambda^2-Q^2\gamma_{\mathbf k}^2},\quad Q=\tfrac z2JA,$$

with two self-consistency conditions:

$$2S+1=\frac1N\sum_{\mathbf k}\frac{\lambda}{\omega_{\mathbf k}}\coth\frac{\omega_{\mathbf k}}{2T},\qquad1=\frac{zJ}{2N}\sum_{\mathbf k}\frac{\gamma_{\mathbf k}^2}{\omega_{\mathbf k}}\coth\frac{\omega_{\mathbf k}}{2T}.$$

$\lambda$ keeps the number of bosons right, as the chemical potential does in Hubbard I or slave-boson theory. A gap means short-range order. If the gap closes the bosons **condense**: that is Néel order. SU($N$) magnets with *fermions* instead give dimers and flux phases. With other fillings of the constraint they're realised with cold strontium atoms.

## 35.6 Spin liquids

Anderson (1973): on frustrated lattices the ground state may be a superposition of many singlet coverings, a **resonating valence bond** state without any order. In mean field spinons move freely in a fixed gauge pattern. Whether they stay free depends on the fluctuations of the gauge field:

| Spin liquid | Spinons | Signature |
|---|---|---|
| gapped $Z_2$ | gapped, with visons | topological order, module 36 |
| Dirac U(1) | Dirac cones | power laws |
| Spinon Fermi surface | metal of neutral particles | $C\propto T$ in an insulator |
| Chiral | edge modes | quantised heat Hall effect |
| Kitaev | Majorana fermions | exactly solvable on the honeycomb |

The $\Sigma$ of the physical electron is then a convolution of spinon and charge carrier (module 23), broad everywhere. Candidates: herbertsmithite (kagome), α-RuCl₃, triangular organic salts. None is settled.

:::quiz multi
Which statements are right?
- [x] Schwinger-boson condensation describes magnetic order
- [x] In 2D a Heisenberg magnet has a finite correlation length at any $T>0$
- [ ] Spinons can be created one at a time by a local operator
- [x] A spin liquid can have long-range entanglement without any order parameter
> A local spin flip changes $S$ by 1 and creates spinons in pairs.
:::

## This module on one page

- $J=4t^2/U$; Marshall, Lieb, LSM, Haldane.
- Spin waves $zJS\sqrt{1-\gamma^2}$, $m=0.303$ in 2D.
- Berry phase → $\theta=2\pi S$ → gap for integer chains.
- Schwinger bosons: $\lambda$ and $Q$ as self-energies, order = condensation.
- Spin liquids: fractional particles in gauge fields.

| Common mistake | Better |
|---|---|
| Wick's theorem for spin operators | Use bosons or fermions with a constraint |
| No order = nothing happens | Gaps, edges and topology remain |

## Challenge questions

**1.** Why does a ferromagnet have no zero-point reduction?

:::answer
The fully polarised state is an exact eigenstate: the order parameter $\sum\mathbf S_i$ commutes with $H$. The staggered moment doesn't.
:::

**2.** Estimate the correlation length of La₂CuO₄ at 350 K ($J=1500$ K).

:::answer
$\xi/a\approx0.5\,\ee^{2\pi\cdot0.18\cdot1500/350}=0.5\,\ee^{4.85}\approx64$, about 240 Å. Néel order at 325 K needs only a tiny coupling between the planes, $J_\perp(\xi/a)^2\sim T$.
:::

## Plan your project: Haldane's gap and Schwinger bosons

(a) Gaps of spin-½ and spin-1 rings by Lanczos, as a function of length. (b) Solve the Schwinger-boson equations on the square lattice against temperature: gap, correlation length and the moment at $T=0$.

**Plan before you code.** (a) total $S^z=0$ for the ground state, $S^z=1$ for the lowest triplet. (b) for given $T$ and ratio $\eta=\frac Q\lambda$ the first equation fixes $\frac\lambda T$, the second gives $J/T$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
rng = np.random.default_rng(1)

def ring(S, L, M):
    """Matrix-free Heisenberg ring in the sector Sz = M: returns H as a function, and the dimension."""
    d = int(2 * S + 1); n = np.arange(d**L); dig = np.array([n // d**i % d for i in range(L)])
    keep = dig.sum(0) == round(S * L - M); idx = np.full(d**L, -1); idx[n[keep]] = np.arange(keep.sum()); dig = dig[:, keep]; st = n[keep]
    m = S - dig; diag = sum(m[i] * m[(i + 1) % L] for i in range(L)); hop = []
    up = lambda x: np.sqrt(np.clip(S * (S + 1) - x * (x + 1), 0, None)); dn = lambda x: np.sqrt(np.clip(S * (S + 1) - x * (x - 1), 0, None))
    for i in range(L):
        j = (i + 1) % L
        for a, b in ((i, j), (j, i)):                              # S+_a S-_b / 2
            ok = (dig[a] > 0) & (dig[b] < d - 1); s = np.nonzero(ok)[0]
            hop.append((s, idx[st[ok] - d**a + d**b], 0.5 * up(m[a][ok]) * dn(m[b][ok])))
    def H(v):
        w = diag * v
        for s, t, x in hop: w += np.bincount(t, x * v[s], len(v))
        return w
    return H, int(keep.sum())
def lowest(H, n, m=90):
    v = rng.normal(size=n); V, a, b, old = [v / np.linalg.norm(v)], [], [], 9e9
    for k in range(min(m, n)):
        w = H(V[-1]); a.append(V[-1] @ w)
        for u in V: w = w - (u @ w) * u
        e = np.linalg.eigvalsh(np.diag(a) + np.diag(b, 1) + np.diag(b, -1))[0]; b.append(np.linalg.norm(w))
        if abs(e - old) < 1e-11 or b[-1] < 1e-9: break
        old = e; V.append(w / b[-1])
    return e
print("gap to the lowest triplet of Heisenberg rings (J = 1)")
g = {}
for S, Ls in ((0.5, (4, 6, 8, 10, 12, 14)), (1, (4, 6, 8, 10))):
    g[S] = [lowest(*ring(S, L, 1)) - lowest(*ring(S, L, 0)) for L in Ls]
    print(f"   spin {S}: " + "  ".join(f"L={L}: {x:.4f}" for L, x in zip(Ls, g[S])) + "   gap x L: " + " ".join(f"{L*x:.2f}" for L, x in zip(Ls, g[S])))
x = g[1]; ex = [c - (c - b) ** 2 / (c - 2 * b + a) for a, b, c in zip(x, x[1:], x[2:])]
print(f"   spin 1, infinite chain by Aitken extrapolation: {ex[-1]:.3f}  (exact 0.4105)")

L = 900; k = np.pi * (np.arange(L) + 0.5) / L; g1 = ((np.cos(k)[:, None] + np.cos(k)) / 2)[np.triu_indices(L)] ** 2      # half of one quadrant
w1 = np.where(np.equal(*np.triu_indices(L)), 1.0, 2.0) / L**2
def solve(logd):                                                     # 1 - eta^2 = exp(logd); returns T/J, gap/J, Q/J
    r = np.sqrt(1 - g1 * (1 - np.exp(logd))); lo, hi = 1e-3, 1e5     # lambda / T
    for _ in range(45):
        y = np.sqrt(lo * hi); lo, hi = (y, hi) if np.sum(w1 / r / np.tanh(y * r / 2)) > 2 else (lo, y)
    T = 1 / (y / (2 * np.sum(w1 * g1 / r / np.tanh(y * r / 2))))
    return T, y * T * np.exp(logd / 2), y * T
print("\nSchwinger bosons on the square lattice, S = 1/2 (mean field = large N)\n   T/J     gap/J       correlation length c/(2 gap)    T ln(T/gap)")
out = []
for d in (-2, -4, -6, -8, -10):
    T, gap, lam = solve(d); out.append((T, np.log(T / gap))); print(f"   {T:.3f}   {gap:.5f}     {lam/np.sqrt(2)/gap/2:9.2f}                      {T*np.log(T/gap):.3f}")
(t1, x1), (t2, x2) = out[-2:]
print(f"   gap = T exp(-A/T) with A = {(x2-x1)/(1/t2-1/t1):.2f} J from the last two rows; best known 2 pi rho_s = 1.13 J")
q = 2 * np.pi * (np.arange(1200) + 0.5) / 1200; G = (np.cos(q)[:, None] + np.cos(q)) / 2
print(f"   at T = 0 the condensate takes (2S + 1 - <1/sqrt(1-g^2)>)/2 = {(2-np.mean(1/np.sqrt(1-G**2)))/2:.4f}: the ordered moment")
```

The program prints:

```text
gap to the lowest triplet of Heisenberg rings (J = 1)
   spin 0.5: L=4: 1.0000  L=6: 0.6847  L=8: 0.5227  L=10: 0.4232  L=12: 0.3558  L=14: 0.3071   gap x L: 4.00 4.11 4.18 4.23 4.27 4.30
   spin 1: L=4: 1.0000  L=6: 0.7206  L=8: 0.5936  L=10: 0.5248   gap x L: 4.00 4.32 4.75 5.25
   spin 1, infinite chain by Aitken extrapolation: 0.444  (exact 0.4105)

Schwinger bosons on the square lattice, S = 1/2 (mean field = large N)
   T/J     gap/J       correlation length c/(2 gap)    T ln(T/gap)
   0.856   0.57112          0.96                      0.346
   0.712   0.26372          2.61                      0.708
   0.560   0.10748          7.10                      0.925
   0.436   0.04124         19.30                      1.028
   0.345   0.01542         52.47                      1.071
   gap = T exp(-A/T) with A = 1.23 J from the last two rows; best known 2 pi rho_s = 1.13 J
   at T = 0 the condensate takes (2S + 1 - <1/sqrt(1-g^2)>)/2 = 0.3037: the ordered moment
```

**Line by line.**

- `ring` stores for each bond which states are connected. The number $d$ of spin states is the only difference between spin ½ and 1.
- For spin ½ the gap times $L$ is nearly constant: the gap closes as $\frac1L$. For spin 1 it levels off, and the extrapolation gives Haldane's value within a few hundredths. Nothing in the Hamiltonian hints at the difference. It's the Berry phase.
- In the Schwinger-boson theory two numbers, $\lambda$ and $Q$, are determined self-consistently. The gap is never zero at $T>0$, as Mermin and Wagner demand, but it's exponentially small when cold.
- The exponent $A$ approaches the best known value of $2\pi\rho_s$ as the temperature falls, although the mean field is strictly valid only for many flavours.
- At $T=0$ the sum can't reach $2S+1$: the rest condenses, and equals the moment of spin-wave theory.
:::

**Going further.** Do a triangular lattice, where condensation occurs at the wave vector of 120° order.

## The research frontier

Tensor-network calculations of the kagome antiferromagnet still disagree on whether it is a gapped or a Dirac spin liquid. Rydberg-atom arrays prepared a $Z_2$ liquid in 2021. Kagome metals and altermagnets bring these ideas back to itinerant electrons.

**Read next.** Module 36: topological order.

## Sixteen books, one chapter

:::merge
all: Without charge motion spins remain, and Berry phases and dimension decide between order and quantum disorder.
auerbach 1:35.1; 2:35.1; 4:35.2; 5:35.2; 6:35.3; 7:35.1; 8:35.2; 9:35.3; 10:35.4; 11:35.3; 12:35.4; 13:35.4; 14:35.5; 15:35.4; 16:35.5; 17:35.5; 18:35.5; 19:35.6 | is the guide for the whole module, from superexchange to Schwinger bosons.
fradkin 5:35.2,35.4; 7:35.4; 8:35.6 | derives sigma models and topological terms in one and two dimensions, then mean-field spin liquids.
wen 9:35.6 | classifies spin liquids by the symmetry of their mean-field patterns.
altland 9:35.4 | explains topological terms with the spin chain as example.
coleman 16:35.5 | uses the same large-N logic for heavy electrons.
differ: Normalisation of the sigma-model coupling g, and J with or without a factor 2.
:::

**Further reading on this topic**

:::books
auerbach | Chapters 10 to 15 and 18 | Spin path integrals and Schwinger bosons
fradkin | Chapters 5, 7 and 8 | Field theory of magnets
:::
