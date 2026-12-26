---
title: "Dynamical Mean-Field Theory"
part: Part IV · Strong Correlation
focus: ★★★ Core
time: 9 h
summary: A self-energy that is local but fully dynamic. The limit of many neighbours; mapping the lattice to an impurity; the self-consistency loop; impurity solvers and iterated perturbation theory; the Mott transition with three peaks, coexistence and critical end point; thermodynamics and double occupancy; Hund's metals; DFT + DMFT and double counting; and limits. Project - the Mott transition on the Bethe lattice.
tag: Scenario 12. Solve one site exactly and let the rest of the crystal be its bath.
first: 1,2,3,5
---

Weak-coupling theories describe metals, atomic theories describe Mott insulators. In real transition-metal oxides both characters live in the same electron. Dynamical mean-field theory (Metzner, Vollhardt, Georges, Kotliar, from 1989 on) treats them on equal footing by one assumption: $\Sigma$ doesn't depend on momentum.

:::start
plain: To understand a family in a town, study one house in detail and let the rest of the town be "the neighbourhood". But the neighbourhood is made of similar houses. So require that the house you studied looks like the average house of the neighbourhood. Repeat until both agree.
can: write the DMFT loop
can: run a simple solver and find the Mott transition
can: explain what DFT + DMFT adds
words: dynamical mean-field theory, Weiss field, impurity solver, iterated perturbation theory, Mott transition, Hubbard band, Hund's metal, double counting
:::

## 21.1 Many neighbours

With $z$ neighbours the hopping must be scaled as $t=t^*/\sqrt z$ to keep the kinetic energy finite. Then $G_{ij}\sim z^{-|i-j|/2}$, and in the skeleton expansion all diagrams in which two *different* sites are connected by three or more lines vanish for $z\to\infty$. What remains is **local**:

$$\Sigma_{ij}(\omega)=\delta_{ij}\,\Sigma(\omega),\qquad\Phi[G]=\sum_i\Phi_{\rm atom}[G_{ii}].$$

Local doesn't mean static: all quantum fluctuations in time on a site are kept. (Static mean-field theory drops these too.) In three dimensions, $z=6$ to 12, it's a good approximation in many cases.

## 21.2 The loop

An impurity with the same local interaction has the same functional $\Phi_{\rm atom}$. So choose its bath such that its $G$ equals the local $G$ of the lattice:

1. Guess $\Sigma(\ii\omega_n)$.
2. Lattice: $G_{\rm loc}=\int\frac{\rho(\epsilon)}{\ii\omega_n+\mu-\epsilon-\Sigma}\dd\epsilon$.
3. Weiss field: $\mathcal G^{-1}=G_{\rm loc}^{-1}+\Sigma$. Its hybridisation is $\Delta=\ii\omega_n+\mu-\mathcal G^{-1}$.
4. Solve the impurity: bath $\mathcal G$ and interaction $U$ → new $\Sigma$.
5. Back to 2 until converged.

:::feyn Cut out one site, and replace the crystal by a bath that must be found self-consistently
o 1.2 1.2 0.35 U
g 0.2 0.4 0.9 0.95
g 1.5 0.95 2.2 0.4
g 0.2 2 0.9 1.45
g 1.5 1.45 2.2 2
o 0 0.2 0.25 U
o 2.4 0.2 0.25 U
o 0 2.2 0.25 U
o 2.4 2.2 0.25 U
t 3.9 1.25 →
o 5.8 1.2 0.35 U
G 6.15 1.2 8 1.2 -0.5 bath 𝒢
:::

It's the CPA (module 8) with a fluctuating instead of a frozen potential. For the Bethe lattice step 3 simplifies: $\Delta=\frac{D^2}4G$.

| | |
|---|---|
| **Scenario** | strong local interaction, high coordination or temperature |
| **Diagrams** | all skeletons with one site |
| **Self-energy** | that of an Anderson impurity in a self-consistent bath |
| **Valid** | non-local correlation small: not too close to order, not in 1D |
| **Cost** | the impurity solver |

:::quiz single
Why is DMFT called a mean-field theory although it contains strong fluctuations?
- [ ] Because it uses averages in time
- [ ] Because $U$ is replaced by its mean
- [ ] Because it's wrong
- [x] Because fluctuations in space are frozen: the neighbours enter only by an average bath
> In time all quantum fluctuations on the site are kept.
:::

## 21.3 Solvers

- **IPT**: second order in $U$ with $\mathcal G$. At half filling it's exact for $U\to0$ and for the atom. Fast, qualitative.
- **Continuous-time quantum Monte Carlo** (CT-HYB, CT-INT): exact with statistical errors, imaginary time (module 33).
- **NRG**: real frequencies, excellent at low energy, one or two orbitals.
- **Exact diagonalisation** with some bath sites; tensor-network solvers.
- **Hubbard I**: no bath in $\Sigma$, for localised $f$ shells.
- **Neural networks** trained on such data: approximate, instantaneous.

:::exercise A DMFT loop with IPT
Bethe lattice, half filling, $D=1$. Write `dmft(U, beta, start)` that returns $\Sigma(\ii\omega_n)$ without the Hartree term, from a metallic start (`"metal"`: $\Sigma=0$) or an insulating one (`"insulator"`: $\Sigma=\frac{U^2}{4\ii\omega_n}$).

```python starter
import numpy as np, mb

def dmft(U, beta, start="metal", loops=60, n=256):
    iw = 1j * mb.matsubara(beta, n)
    S = 0 * iw if start == "metal" else U**2 / 4 / iw
    G = mb.bethe(iw - S)
    tau, g = mb.iw_to_tau(G, beta, 1024)
    return mb.tau_to_iw(U**2 * g**2 * g[::-1], beta, n)
```

```python solution
import numpy as np, mb

def dmft(U, beta, start="metal", loops=60, n=256):
    iw = 1j * mb.matsubara(beta, n)
    S = 0 * iw if start == "metal" else U**2 / 4 / iw
    for _ in range(loops):
        G = mb.bethe(iw - S)
        weiss = 1 / (iw - G / 4)                         # D^2/4 G is the hybridisation
        tau, g = mb.iw_to_tau(weiss, beta, 1024)
        S = mb.tau_to_iw(U**2 * g**2 * g[::-1], beta, n)
    return S
```

```python tests
import numpy as np, mb
beta = 40.0; w0 = np.pi / beta
Z = lambda S: 1 / (1 - S[0].imag / w0)
check(0.75 < Z(dmft(0.8, beta)) < 0.9, "weak coupling: a good metal")
check(Z(dmft(4.0, beta)) < 0.05, "strong coupling: insulating")
S = dmft(4.0, beta)
check(-4.0 < S[0].imag * w0 < -3.0, "a pole at zero, a little weaker than U^2/4 of the atom")
```

**Line by line.**

- The one-shot starter uses $G_0$ of the lattice as a bath. The loop makes the bath react to the formation of a gap.
- $\Delta=\frac14G$ closes the loop without any integral over the band.
- For a gapped $G$ the bath is gapped too: the insulator sustains itself. So is the metal. That's the reason for coexistence.
:::

## 21.4 The Mott transition

At half filling with growing $U$ (in units of the half bandwidth $D$):

- $U\lesssim D$: a normal metal.
- $U\approx2$ to 2.5: **three peaks**. Two Hubbard bands at $\pm U/2$ and a narrow quasiparticle peak whose *height* stays pinned at the free value (Luttinger, module 19). Its width $ZD$ shrinks.
- $U_{c2}\approx2.9$ (IPT 3.3): $Z\to0$ and the metal ends. The effective mass diverges.
- Insulating solutions exist down to $U_{c1}\approx2.4$ (IPT 2.6). Between them both exist. At $T>0$ a **first-order** line ends in a critical point at $T_c\approx0.03D$, like water and steam.

:::widget dmft
:::

In V₂O₃ one sees this line with pressure or doping, in organic salts also. The insulator has entropy $\ln2$ per site from free spins, so *heating* turns the metal into an insulator (Pomeranchuk effect). At low $T$ antiferromagnetic order often hides the transition.

:::exercise Double occupancy from Σ
The equation of motion gives $U\langle n_\up n_\dn\rangle=\frac1\beta\sum_n\Sigma(\ii\omega_n)G(\ii\omega_n)\ee^{\ii\omega_n0^+}$ with the full $\Sigma$. At half filling with $\Sigma'=\Sigma-\frac U2$: $\ \langle n_\up n_\dn\rangle=\frac14+\frac{1}{U\beta}\sum\Sigma'G$. Write `docc(S, G, U, beta)` from arrays for $n\ge0$, with the tail $\frac{U^2}{4(\ii\omega_n)^2}$ of the product summed exactly.

```python starter
import numpy as np

def docc(S, G, U, beta):
    return 0.25 + 2 / (U * beta) * np.sum((S * G).real)
```

```python solution
import numpy as np

def docc(S, G, U, beta):
    w = (2 * np.arange(len(S)) + 1) * np.pi / beta
    tail = -U**2 / 4 / w**2
    full = -U**2 / 4 * beta**2 / 8                      # sum over n >= 0 of 1/w^2 = beta^2/8
    return 0.25 + 2 / (U * beta) * (np.sum((S * G).real - tail) + full)
```

```python tests
import numpy as np, mb
b, U = 10.0, 3.0
iw = 1j * mb.matsubara(b, 60)
S = U**2 / 4 / iw
check_close(docc(S, 1 / (iw - S), U, b), 1 / (2 + 2 * np.exp(b * U / 2)), "the atom, exactly", tol=1e-5)
```

**Line by line.**

- For the atom the states are: empty and full with energy $0$, single at $-U/2$ each (from the symmetric point). So $d=\frac{1}{2+2\ee^{\beta U/2}}$.
- With only 60 frequencies the plain sum misses the third digit. The tail repairs it.
:::

## 21.5 Many orbitals

With several orbitals and **Hund's coupling** $J$: filling matters more than $U$. Half-filled shells are pushed to the Mott state ($U_{\rm eff}=U+(N-1)J$). Away from half filling $J$ makes electrons incoherent without a nearby Mott transition: **Hund's metals**, such as iron pnictides and ruthenates, with masses of 2 to 10 and very low coherence temperatures.

## 21.6 DFT + DMFT

For real materials: take bands from density-functional theory, project on localised $d$ or $f$ orbitals (often Wannier functions), add the local interaction, subtract what DFT already contains:

$$\Sigma^{\rm lattice}_{\mathbf k}(\omega)=\sum_{mm'}\ket{\phi_m}\left[\Sigma^{\rm imp}_{mm'}(\omega)-\delta_{mm'}E_{dc}\right]\bra{\phi_{m'}} .$$

The **double counting** $E_{dc}\approx U(n-\frac12)-\frac J2(n-1)$ is the weakest point: not derived but postulated. Results nevertheless: δ-plutonium's volume, spectra of NiO, cerium's collapse, masses in iron superconductors.

:::quiz multi
What can single-site DMFT not describe?
- [ ] A mass that diverges at the Mott transition
- [x] The gap of a one-dimensional Hubbard chain at small $U$
- [x] $d$-wave pairing by short-range spin fluctuations
- [x] Different $\Im\Sigma$ at node and antinode
> All need a self-energy that depends on momentum. See module 22.
:::

:::quiz single
Near $U_{c2}$ on the metallic side the density of states at the Fermi level is
- [x] the same as for $U=0$, in a very narrow energy range
- [ ] proportional to $Z$
- [ ] infinite
- [ ] zero
> $\rho(0)=\rho_0(\mu-\Sigma(0))=\rho_0(0)$: pinned. The weight of the peak, height × width, goes to zero.
:::

:::quiz single
Double counting in DFT + DMFT arises because
- [ ] electrons are counted twice
- [x] the density functional already contains part of the local interaction energy, in an unknown form
- [ ] the k-grid is doubled
- [ ] spin is neglected
> There's no diagrammatic expression for the functional, so the subtraction can only be modelled.
:::

## This module on one page

- $z\to\infty$: $\Sigma$ local. Lattice → impurity in a self-consistent bath.
- Loop: $\Sigma\to G_{\rm loc}\to\mathcal G\to\Sigma$. Bethe: $\Delta=\frac{D^2}4G$.
- Mott: three peaks, $Z\to0$ at $U_{c2}$, coexistence, first order at $T>0$.
- DFT + DMFT: local self-energy minus double counting.
- Missing: momentum dependence.

| Common mistake | Better |
|---|---|
| Solving the impurity with $G$ instead of $\mathcal G$ | The bath excludes the site's own Σ |
| Comparing $U$ in units of $D$ and of $W=2D$ | Always state the unit |

## Challenge questions

**1.** Show that three lines between two sites suppress a diagram for $z\to\infty$.

:::answer
Each line gives $G_{ij}\sim z^{-1/2}$ for neighbours, so three give $z^{-3/2}$. Summation over the $z$ neighbours gives $z^{-1/2}\to0$. With only *two* lines the sum is of order one, but such diagrams are self-energy insertions, already contained in the full $G$ (not skeletons).
:::

**2.** Why does the metal have lower entropy than the insulator?

:::answer
In a metal below its coherence temperature the spins are screened like in the Kondo effect: $S=\gamma T$. In the paramagnetic insulator each site has a free spin with entropy $\ln2$ (in DMFT, which lacks spin exchange between neighbours at $z\to\infty$ in the paramagnetic phase). By Clausius–Clapeyron the line $U_c(T)$ bends to smaller $U$ on heating.
:::

## Plan your project: the Mott transition

(a) Matsubara IPT at $T=0.01D$: $Z$, double occupancy for $U=1\ldots4$ from both starts. Locate $U_{c1},U_{c2}$. (b) Real-frequency IPT: spectral functions for several $U$. Check the pinned height, the Hubbard bands, and print the gap in the insulator.

**Plan before you code.** (b) At $T=0$: with $a^\pm(\omega)=A_{\mathcal G}(\omega)\theta(\pm\omega)$, $-\frac1\pi\Im\Sigma=U^2[a^+*a^+*\tilde a^-+a^-*a^-*\tilde a^+]$, where $\tilde a(\omega)=a(-\omega)$. Convolutions by FFT, real part by Kramers–Kronig.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

T = 0.01; beta = 1 / T; N, M = 512, 2048
iw = 1j * mb.matsubara(beta, N); w0 = iw[0].imag; wn = iw.imag
tau = np.linspace(0, beta, M + 1); h = beta / M; x = iw * h       # the transforms of module 4 as matrices
to_tau = np.exp(-np.outer(tau, iw))
P = np.exp(np.outer(iw, tau))
a0, b0 = (np.exp(x) - 1 - x) / x**2 * h, (np.exp(-x) - 1 + x) / x**2 * h
P[:, 1:-1] *= (a0 + b0)[:, None]; P[:, 0] *= a0; P[:, -1] *= b0

def ipt(U, S, loops=400, tol=1e-6):
    for _ in range(loops):
        weiss = 1 / (iw - mb.bethe(iw - S) / 4)
        g = 2 / beta * (to_tau @ (weiss - 1 / iw)).real - 0.5
        new = 1j * (P @ (U**2 * g**2 * g[::-1])).imag             # half filling: purely imaginary
        if abs(new - S).max() < tol: break
        S = 0.5 * S + 0.5 * new
    return S

def docc(S, U):
    G = mb.bethe(iw - S)
    return 0.25 + 2 / (U * beta) * (np.sum((S * G).real + U**2 / 4 / wn**2) - U**2 * beta**2 / 32)

Us = [1.0, 2.0, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.5, 4.0]
up, dn, S = {}, {}, 0 * iw
for U in Us: up[U] = S = ipt(U, S)                               # follow the metal upwards
S = Us[-1]**2 / 4 / iw
for U in Us[::-1]: dn[U] = S = ipt(U, S)                         # follow the insulator downwards
print("T = 0.01 D     metal branch          insulator branch")
print("  U/D        Z       docc            Z       docc")
for U in Us:
    f = lambda s: f"{1/(1-s[0].imag/w0):6.3f}   {docc(s, U):6.4f}"
    print(f"  {U:3.1f}     {f(up[U])}        {f(dn[U])}   {'  <- two solutions' if abs(up[U][0]-dn[U][0]) > 0.05 else ''}")

M = 3001; w = np.linspace(-9, 9, M); dw = w[1] - w[0]            # real frequencies, T = 0
i = np.arange(M); odd = (i[:, None] - i) % 2 == 1
K = np.zeros((M, M)); K[odd] = (2 / np.pi / (i - i[:, None])[odd]) ; eta = 0.01
def real_ipt(U, start, loops=120):
    S = np.zeros(M, complex) if start == "metal" else U**2 / 4 / (w + 0.05j)
    for _ in range(loops):
        G = mb.bethe(w + 1j * eta - S)
        A = np.clip(-(1 / (w + 1j * eta - G / 4)).imag / np.pi, 0, None); a = 0.0
        if start == "insulator":                                 # the bath level at zero is a sharp state: treat it exactly
            c = M // 2; a = 1 / (1 - (G[c + 9].real - G[c - 9].real) / (18 * dw) / 4)
            A = A * (abs(w) > 0.2); A[c] = a / dw
        p, m = A * (w > 0), A * (w < 0); p[M // 2] = m[M // 2] = A[M // 2] / 2
        n = 4 * M; F = np.fft.rfft
        conv = lambda a, b, c: np.fft.irfft(F(a, n) * F(b, n) * F(c, n), n)[M - 1: 2 * M - 1] * dw * dw
        im = -np.pi * U**2 * (conv(p, p, m[::-1]) + conv(m, m, p[::-1]))
        im[M // 2] += np.pi * U**2 * a**3 / 4 / dw * (a > 0)     # three times the sharp level: a pole, added analytically
        S = 0.5 * S + 0.5 * (K @ im + 1j * im + U**2 * a**3 / 4 / (w + 1j * eta))
    A = -mb.bethe(w + 1j * eta - S).imag / np.pi
    return A, S
print("\nreal frequencies, T = 0")
print("  U/D   A(0)    Z      position of the upper Hubbard band   gap")
data = {}
for U, st in ((0.5, "metal"), (1.0, "metal"), (1.5, "metal"), (2.0, "metal"), (2.5, "metal"), (3.0, "metal"), (3.5, "insulator"), (4.0, "insulator")):
    A, S = real_ipt(U, st); c = M // 2
    Z = 1 / (1 - (S[c + 3].real - S[c - 3].real) / (6 * dw)) if st == "metal" else 0.0
    far = w > 0.35 * U
    gap = 2 * w[(w > 0) & (A > 0.03)][0] if A[c] < 0.1 else 0
    data[U] = (A, Z)
    print(f"  {U:3.1f}  {A[c]:6.3f}  {Z:5.3f}        {w[far][np.argmax(A[far])] if U > 1.6 else float('nan'):5.2f}                          {gap:4.2f}")
print("free height 2/pi =", round(2 / np.pi, 3))
np.savez("/tmp/dmft.npz", w=w, U=list(data), A=[d[0] for d in data.values()], Z=[d[1] for d in data.values()])
```

The program prints:

```text
T = 0.01 D     metal branch          insulator branch
  U/D        Z       docc            Z       docc
  1.0      0.739   0.1674         0.739   0.1674   
  2.0      0.346   0.0911         0.346   0.0911   
  2.4      0.222   0.0640         0.222   0.0640   
  2.5      0.194   0.0576         0.194   0.0576   
  2.6      0.167   0.0514         0.002   0.0237     <- two solutions
  2.7      0.142   0.0455         0.001   0.0210     <- two solutions
  2.8      0.117   0.0397         0.001   0.0191     <- two solutions
  2.9      0.094   0.0341         0.001   0.0174     <- two solutions
  3.0      0.071   0.0287         0.001   0.0160     <- two solutions
  3.1      0.049   0.0236         0.001   0.0148     <- two solutions
  3.2      0.028   0.0187         0.001   0.0137     <- two solutions
  3.5      0.000   0.0112         0.000   0.0112   
  4.0      0.000   0.0083         0.000   0.0083   

real frequencies, T = 0
  U/D   A(0)    Z      position of the upper Hubbard band   gap
  0.5   0.630  0.925          nan                          0.00
  1.0   0.630  0.745          nan                          0.00
  1.5   0.630  0.541          nan                          0.00
  2.0   0.630  0.358         1.27                          0.00
  2.5   0.630  0.210         1.19                          0.00
  3.0   0.630  0.096         1.09                          0.00
  3.5   0.001  0.000         1.91                          1.44
  4.0   0.001  0.000         2.19                          2.02
free height 2/pi = 0.637
```

**Line by line.**

- Going up from the metal and down from the insulator finds both solutions where they coexist. Outside the window the two columns agree. Note the `.imag`: particle–hole symmetry is imposed. Without it rounding errors of size $10^{-16}$ grow in each loop and end in a false solution with the wrong density.
- $Z$ falls steadily and then jumps. The double occupancy jumps too: a first-order transition at finite temperature.
- In (b) three FFTs replace a double integral. The matrix `K` is the Maclaurin formula of module 6.
- $A(0)$ stays close to $2/\pi$ while $Z$ falls by a factor of ten: the pinning theorem. (The finite broadening $\eta$ lowers it slightly for narrow peaks.)
- The Hubbard bands sit near $\pm U/2$, and in the insulator the gap is about $U-2D$ or a little more.
:::

**Going further.** Add doping with the modified IPT, or replace IPT by the NRG of module 20.

## The research frontier

Real-frequency tensor-network and NRG solvers resolve DMFT spectra of three-orbital models at millikelvin. Neural networks as impurity solvers (2025 and 2026 papers) cut the cost by orders of magnitude, at reduced but known accuracy.

**Read next.** Module 22: bringing back the momentum.

## Sixteen books, one chapter

:::merge
all: In high dimension the self-energy is local and equals that of an impurity in a self-consistent bath.
martin 16:21.1,21.2,21.4; 18:21.3; 19:21.5; 20:21.6; 3:21.4 | is the main source here: foundations, solvers and materials in five chapters.
coleman 18:21.4 | puts Mott physics into the context of mixed valence.
bruus 9:21.4 | shows how Hubbard bands arise from equations of motion.
mahan 6:21.4 | describes the Hubbard model before DMFT.
economou 7:21.1; 13:21.4 | prepares the idea through CPA.
altland 5:21.4 | discusses the Mott insulator's magnetic exchange.
stefanucci 11:21.1; 17:21.2 | has the functional language in which DMFT is one line.
differ: Units: U/D, U/W, U/t*, with W = 2D = 4t* on the Bethe lattice.
:::

**Further reading on this topic**

:::books
georges | Sections on the Bethe lattice and the Mott transition | The standard review
kotliar | DFT + DMFT part | Real materials
:::
