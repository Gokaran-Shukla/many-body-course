---
title: "Hedin's Equations, Vertices and Conservation"
part: Part II · Self-Energies, One by One
focus: ★★ Important
time: 8 h
summary: The exact framework behind all approximations. The five equations of Hedin; the vertex; the functional Φ and conserving approximations; Ward identities checked on a computer; the Bethe–Salpeter equation and excitons; parquet diagrams; why adding diagrams can break positivity; and a map of the diagram classes. Project - optical absorption with excitons from a Bethe–Salpeter equation.
tag: One closed set of equations, one functional, and the rule that tells which approximations keep conservation laws.
first: 1,3,4,5
---

Bubbles, ladders, spin fluctuations: which diagrams belong together, and what do we lose by leaving some out? Two exact structures answer. Hedin's equations show what is missing in GW. The functional $\Phi$ of Luttinger, Ward, Baym and Kadanoff shows which selections conserve charge, momentum and energy.

:::start
plain: If you simplify the rules of bookkeeping, money may appear from nowhere. Some simplifications are safe: those where every entry in one column has its partner in another. The functional Φ is the double-entry bookkeeping of many-body theory.
can: state Hedin's equations and name each piece
can: decide whether an approximation is conserving
can: solve a Bethe–Salpeter equation for an exciton
words: vertex function, Hedin's equations, conserving approximation, Luttinger–Ward functional, Ward identity, Bethe–Salpeter equation, exciton, parquet diagram
:::

## 15.1 Five equations

With $1=(\mathbf r_1,\sigma_1,t_1)$ and integration over repeated labels:

$$\begin{aligned}
G&=G_0+G_0\Sigma G\\
\Sigma(1,2)&=\ii\,G(1,3)\,\Gamma(3,2;4)\,W(4,1^+)\\
W&=V+VPW\\
P(1,2)&=-\ii\,G(1,3)\,\Gamma(3,4;2)\,G(4,1^+)\\
\Gamma(1,2;3)&=\delta(1,2)\delta(1,3)+\frac{\delta\Sigma(1,2)}{\delta G(4,5)}G(4,6)G(7,5)\Gamma(6,7;3)
\end{aligned}$$

They are exact and closed. $\Gamma=1$ gives $GW$. The **vertex** $\Gamma$ says how the electron, surrounded by its cloud, couples to a potential. One round of iteration from GW gives the first vertex correction, whose lowest order is the second-order exchange diagram that GW lacks.

:::feyn Exact self-energy (left), and the first correction to the vertex (right)
g 0 1 1 1
G 1 1 3.2 1
o 3.6 1 0.42 Γ
g 4 1 5 1
W 1 1 3.6 0.6 0.8
g 6.5 2 7.3 1.2
g 7.3 1.2 8.1 0.4
g 8.1 0.4 8.9 1.2
g 8.9 1.2 9.7 2
W 7.3 1.2 8.9 1.2
w 8.1 0.4 8.1 -0.5
:::

:::quiz single
In solids one often finds that a vertex in $P$ alone (time-dependent DFT kernel) improves $W$ but worsens the gap, and a vertex in both $P$ and $\Sigma$ nearly restores the GW result. What does this suggest?
- [ ] The Coulomb force is wrong
- [ ] GW is exact
- [x] Corrections in $W$ and in $\Sigma$ partly cancel, so they must be included consistently or not at all
- [ ] Vertices are useless
> The same cancellation appears in the electron gas (Ward identity). It explains why the simple one-shot GW does well for so many materials.
:::

## 15.2 The functional Φ

Draw all closed diagrams without self-energy insertions ("skeletons"), each with its symmetry factor. The sum $\Phi[G]$ generates the self-energy by *cutting one line*:

$$\Sigma(1,2)=\frac{\delta\Phi[G]}{\delta G(2,1)} .$$

The grand potential is $\Omega=\Phi-\operatorname{Tr}\Sigma G+\operatorname{Tr}\ln G$ (up to conventions), stationary with respect to $G$ exactly when Dyson's equation holds. **Baym's theorem**: if an approximate $\Sigma$ comes from *some* $\Phi$ and is solved self-consistently, then number, momentum, angular momentum and energy are conserved, and different routes to the density or the energy agree.

| Method | Φ | Conserving? |
|---|---|---|
| Hartree–Fock | two first-order diagrams | yes |
| second Born, sc | second order | yes |
| sc$GW$ | all rings | yes |
| FLEX, T-matrix, sc | rings + ladders | yes |
| DMFT | all *local* skeletons | yes, locally |
| $G_0W_0$ | – | no |

:::quiz single
You build a self-energy from a functional Φ but evaluate it with a non-interacting $G_0$. Is particle number conserved?
- [ ] Yes, if Φ has rings only
- [ ] Only for bosons
- [ ] Yes, always
- [x] Not in general; self-consistency is part of the theorem
> Baym's proof needs the same $G$ on both sides.
:::

## 15.3 Ward identities

Conservation of charge links the vertex to the self-energy. For static impurities (SCBA) one can see it in one line. From $\Sigma=\gamma^2\sum_kG_k$ follows

$$\Sigma^R-\Sigma^A=\gamma^2\sum_k(G^R_k-G^A_k)=\gamma^2\sum_kG_k^RG_k^A\left(\Sigma^R-\Sigma^A-2\ii\eta\right).$$

So $\gamma^2\sum G^RG^A=1$ for $\eta\to0$: the ladder of dashed lines between $G^R$ and $G^A$ *diverges* at zero frequency and momentum. This divergence is the diffusion pole, the statement that charge can only spread, not vanish.

:::exercise A Ward identity
For a semicircular band with SCBA scattering (`gamma`), compute $1-\gamma^2\int\rho(\epsilon)|G(\epsilon,\omega+\ii\eta)|^2\dd\epsilon$ numerically (`ward`) and compare with $\frac{\eta}{\eta+|\Im\Sigma|}$. Return both.

```python starter
import numpy as np, mb

def ward(w, gamma, eta):
    z = w + 1j * eta
    S = gamma**2 * mb.bethe(np.array([z]))[0]
    e = np.linspace(-1, 1, 200001); rho = 2 / np.pi * np.sqrt(1 - e * e)
    lad = gamma**2 * np.sum(rho / abs(z - e - S) ** 2) * (e[1] - e[0])
    return 1 - lad, eta / (eta + abs(S.imag))
```

```python solution
import numpy as np, mb

def ward(w, gamma, eta):
    z = w + 1j * eta
    S = -0.1j
    for _ in range(4000):
        S = 0.5 * S + 0.5 * gamma**2 * mb.bethe(np.array([z - S]))[0]
    e = np.linspace(-1, 1, 200001); rho = 2 / np.pi * np.sqrt(1 - e * e)
    lad = gamma**2 * np.sum(rho / abs(z - e - S) ** 2) * (e[1] - e[0])
    return 1 - lad, eta / (eta + abs(S.imag))
```

```python tests
for w, eta in ((0.0, 0.05), (0.3, 0.01), (0.3, 0.001)):
    a, b = ward(w, 0.3, eta)
    check(abs(a - b) < 0.02 * b + 1e-6, f"identity holds at w = {w}, eta = {eta}")
```

**Line by line.**

- The identity holds only if the *same* $\Sigma$ is used on both sides, i.e. for the self-consistent solution. The starter with a one-shot Born $\Sigma$ violates it: charge isn't conserved.
- As $\eta\to0$ the left side vanishes: the ladder sum $\frac1{1-\gamma^2\sum G^RG^A}$ diverges.
:::

## 15.4 The Bethe–Salpeter equation

Light creates an electron *and* a hole. The response is a two-particle function. From GW and $\frac{\delta\Sigma}{\delta G}\approx\ii W$:

$$(E_{c\mathbf k}-E_{v\mathbf k})A_{vc\mathbf k}+\sum_{v'c'\mathbf k'}\left[2\bar v-W\right]_{vc\mathbf k}^{v'c'\mathbf k'}A_{v'c'\mathbf k'}=\Omega A_{vc\mathbf k}.$$

An eigenvalue problem for pairs: **attraction** $W$ between electron and hole (ladders), and repulsive exchange $\bar v$ (bubbles, only for singlets). Eigenvalues below the gap are **excitons**. In bulk GaAs they are bound by 4 meV, in monolayer MoS₂ by about 0.5 eV, since a thin layer screens little.

:::exercise An exciton on a chain
Electron and hole on a chain with pair energy $E_k=E_g+2T(1-\cos k)$ and a contact attraction $-V$. Write `exciton(V, T, N)` for the binding energy by diagonalising the $N\times N$ matrix in $k$, and compare with the exact $\sqrt{V^2+4T^2}-2T$.

```python starter
import numpy as np

def exciton(V, T=1.0, N=400):
    return V
```

```python solution
import numpy as np

def exciton(V, T=1.0, N=400):
    k = 2 * np.pi * np.arange(N) / N
    H = np.diag(2 * T * (1 - np.cos(k))) - V / N * np.ones((N, N))
    return -np.linalg.eigvalsh(H)[0]
```

```python tests
import numpy as np
for V in (0.5, 2.0, 8.0):
    check_close(exciton(V), np.sqrt(V**2 + 4) - 2, f"V = {V}", tol=1e-3)
```

**Line by line.**

- A contact force in real space is a constant matrix in $k$: every $k$ couples to every other.
- In one dimension any attraction binds. For weak $V$ the energy is $V^2/4T$.
:::

:::quiz single
Which interaction binds the electron and hole of an exciton?
- [ ] The phonon self-energy
- [ ] The bare exchange
- [x] The screened direct attraction $W$
- [ ] Pauli's principle
> Exchange with the bare force acts only for singlets and is repulsive. It splits bright and dark excitons.
:::

## 15.5 Parquet

Bubbles, particle–particle ladders and particle–hole ladders feed each other: the result of one channel is the interaction in the next. Summing all combinations consistently gives the **parquet equations**, which obey crossing symmetry (the Pauli principle for two particles) and treat competing orders equally. They are expensive, since a vertex depends on three momenta and frequencies. In one dimension at low energy they are equivalent to the renormalisation group (module 24 and 31).

## 15.6 Positivity

A self-energy must have $-\Im\Sigma\ge0$. Second order, GW and the ladders have the form $\sum|\text{amplitude}|^2\delta(\dots)$, so all is well. Adding the *next* diagram, e.g. the exchange correction to GW, gives products of two *different* amplitudes, and $A(\omega)$ can go negative in places. The way out is to complete the square: include those further diagrams that make $|a+b|^2$ out of $|a|^2+2\Re a^*b$ (Stefanucci, van Leeuwen and co-workers). ADC methods of quantum chemistry are built on the same idea.

:::quiz multi
Which approximations guarantee a non-negative spectral function?
- [x] Second Born with the bubble and exchange diagram together
- [x] GW
- [ ] GW plus the first vertex correction, without further care
- [x] CPA
> Second order with exchange is $\frac12|V_{\rm direct}-V_{\rm ex}|^2$, a perfect square. GW + first-order vertex contains an unpaired cross term.
:::

## This module on one page

- Hedin: $G,\Sigma,P,W,\Gamma$. $\Gamma=1$ is GW.
- $\Sigma=\delta\Phi/\delta G$ and self-consistency → conservation.
- Ward identities link vertices to self-energies. Ladders restore charge conservation.
- Bethe–Salpeter: electron–hole attraction $W$, excitons.
- Vertex corrections need complete squares to stay positive.

| Common mistake | Better |
|---|---|
| Dressing $G$ but not the vertex in a conductivity | Use the ladder that matches $\Sigma$ |
| Trusting a spectrum with negative parts | Complete the square |

## Challenge questions

**1.** Why is $G_0W_0$ not conserving, and does it matter for a band gap?

:::answer
$\Sigma[G_0]$ isn't evaluated with its own $G$. The density from the resulting $G$ can deviate from the right number of electrons (by some per cent in the electron gas). For the position of peaks this matters little. In transport, where currents must be equal at both contacts, it would be fatal.
:::

**2.** Draw $\Phi$ for second order in the Hubbard model and cut it.

:::answer
A closed diagram with two interactions and two bubbles, one of $G_\up G_\up$ and one of $G_\dn G_\dn$, connected by two $U$ lines: $\Phi^{(2)}=-\frac{U^2}{2}\int G_\up(1,2)G_\up(2,1)G_\dn(1,2)G_\dn(2,1)$. Cutting one of the two $G_\up$ lines gives $-U^2G_\up(1,2)G_\dn(1,2)G_\dn(2,1)$. The factor ½ is cancelled by the two equivalent lines.
:::

## Plan your project: optical absorption with excitons

Take a chain of $N=400$ cells with a gap of 2, pair band $E_k=2+2T(1-\cos k)$, $T=0.5$, and a soft Coulomb attraction $W(x)=\frac{V}{\sqrt{x^2+1}}$ (cut at large distance by $\ee^{-|x|/60}$). Solve the Bethe–Salpeter equation, print the exciton series, and compare absorption with and without attraction. Then add the exchange term.

**Plan before you code.** Work in the relative coordinate $x$: kinetic part is a hopping chain, $W$ is diagonal, exchange acts only at $x=0$. Oscillator strength is $|\psi(x=0)|^2$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

N, T, gap = 801, 0.5, 2.0
x = np.arange(N) - N // 2
kin = np.diag(np.full(N, gap + 2 * T)) - T * (np.eye(N, k=1) + np.eye(N, k=-1))

def bse(V, J=0.0):                                       # J: exchange (repulsive, contact)
    W = V / np.sqrt(x**2 + 1.0) * np.exp(-abs(x) / 60)
    H = kin - np.diag(W); H[N // 2, N // 2] += J
    e, v = np.linalg.eigh(H)
    return e, v[N // 2] ** 2                             # energies and oscillator strengths

def absorb(e, f, w, eta=0.03):
    return (f * eta / np.pi / ((w[:, None] - e) ** 2 + eta**2)).sum(1)

w = np.linspace(0.8, 4.6, 381); dw = w[1] - w[0]
for V in (0.3, 1.0):
    e, f = bse(V)
    b = np.where(e < gap)[0]
    bright = [i for i in b if f[i] > 1e-6][:4]
    print(f"V = {V}: {len(b)} states below the gap; bright ones (binding energy, strength):",
          ", ".join(f"({gap-e[i]:.3f}, {f[i]:.3f})" for i in bright))
    print(f"         share of the total absorption in excitons: {f[b].sum():.2f},  sum of all strengths {f.sum():.6f}")
e0, f0 = bse(0.0); e1, f1 = bse(1.0); e2, f2 = bse(1.0, 0.4)
print("\n  photon energy   no attraction   with excitons   with excitons + exchange")
for E in (1.2, 1.4, 1.6, 1.8, 2.05, 2.5, 3.5):
    i = np.argmin(abs(w - E))
    print(f"      {E:4.2f}         {absorb(e0,f0,w)[i]:8.3f}        {absorb(e1,f1,w)[i]:8.3f}          {absorb(e2,f2,w)[i]:8.3f}")
print("lowest exciton: triplet (no exchange) %.3f, singlet %.3f" % (e1[0], e2[0]))
m1 = lambda e, f: np.sum(e * f)
print("first moment without / with attraction: %.4f / %.4f, difference = -W(0) = %.4f" % (m1(e0, f0), m1(e1, f1), m1(e1, f1) - m1(e0, f0)))
```

The program prints:

```text
V = 0.3: 9 states below the gap; bright ones (binding energy, strength): (0.156, 0.261), (0.015, 0.010), (0.003, 0.002), (0.001, 0.000)
         share of the total absorption in excitons: 0.27,  sum of all strengths 1.000000
V = 1.0: 16 states below the gap; bright ones (binding energy, strength): (0.677, 0.459), (0.146, 0.052), (0.052, 0.014), (0.022, 0.006)
         share of the total absorption in excitons: 0.54,  sum of all strengths 1.000000

  photon energy   no attraction   with excitons   with excitons + exchange
      1.20            0.005           0.276             0.041
      1.40            0.008           0.654             0.464
      1.60            0.014           0.072             0.167
      1.80            0.039           0.170             0.107
      2.05            0.912           0.305             0.287
      2.50            0.367           0.344             0.340
      3.50            0.367           0.056             0.161
lowest exciton: triplet (no exchange) 1.323, singlet 1.471
first moment without / with attraction: 3.0000 / 2.0000, difference = -W(0) = -1.0000
```

**Line by line.**

- The relative motion of electron and hole is a particle on a chain with $T=t_e+t_h$ in a potential well. The Bethe–Salpeter equation is a hydrogen problem on a lattice.
- Every second state is odd and has $\psi(0)=0$: dark excitons.
- At $V=1$ most of the absorption sits in the first exciton, and the edge of the continuum almost disappears. In one dimension this is known from carbon nanotubes and polymers.
- The sum of strengths is always 1: attraction only moves weight. Its first moment shifts by $-W(0)$: a sum rule as useful as those of $\Sigma$.
- Exchange pushes the singlet up and leaves the triplet: the singlet–triplet splitting known from organic semiconductors.
:::

**Going further.** Make $W$ depend on frequency by adding a boson, and see when the static approximation breaks.

## The research frontier

June 2026 brought a construction of vertex corrections (G3W2 class) with guaranteed positive spectra from quantum chemistry's ADC scheme, and other groups reported positive-definite vertex-corrected self-energies near coupled-cluster accuracy. In solids, full-vertex theories for real materials are just beginning.

**Read next.** Part III: electrons and other particles. Module 16 starts with phonons.

## Sixteen books, one chapter

:::merge
all: Vertex functions complete the theory, and approximations that come from a functional keep conservation laws.
stefanucci 10:15.1,15.3; 11:15.2; 12:15.2,15.3; 14:15.4,15.5 | is the main source: Hedin's equations, Φ-derivable approximations and Bethe–Salpeter, all with proofs.
martin 8:15.2; 10:15.1; 14:15.4; 15:15.1,15.6 | tells the same story by functional derivatives, with applications to solids.
agd 2:15.1,15.5 | introduces the vertex part and its integral equations.
mattuck 10:15.1; 11:15.2 | explains the vertex by pictures.
mahan 8:15.3; 9:15.4 | has Ward identities and excitons in optical spectra.
bruus 16:15.3 | derives the conserving ladder for impurities.
coleman 10:15.3; 8:15.2 | uses the Luttinger–Ward functional for thermodynamics.
fetter 5:15.1 | writes the exact equations for polarisation.
altland 4:15.1 | links the vertex with generating functions.
kadanoff 5:15.1,15.2 | introduces generating functionals and conserving approximations.
differ: Γ denotes the three-point vertex (Hedin) or the four-point one (Abrikosov, Rohringer). Φ and Y, Ψ functionals differ by the choice of variables G or (G, W).
:::

**Further reading on this topic**

:::books
stefanucci | Chapters 11 and 12 | Functionals and conservation, complete
onida | Sections on Bethe–Salpeter | Excitons in real materials
:::
