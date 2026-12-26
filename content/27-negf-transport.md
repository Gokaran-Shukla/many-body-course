---
title: "Quantum Transport with Interactions"
part: Part V · Response and Non-Equilibrium
focus: ★★★ Core
time: 8 h
summary: Currents through interacting nanostructures. The Meir–Wingreen formula and when it reduces to Landauer; self-energies in a biased system; electron–phonon scattering in self-consistent Born approximation, current conservation and inelastic signals; Coulomb blockade by equations of motion; Kondo conductance; dephasing; and how first-principles codes do it. Project - inelastic tunnelling through a level coupled to a vibration.
tag: Scenario 16. Leads, bias and collisions, all as self-energies in one equation.
first: 1,2,3,4
---

A molecule between contacts, a tunnel junction with phonons, a transistor of a few atoms: a finite region with interaction, coupled to large leads with different chemical potentials. NEGF puts everything into $\Sigma$: leads exactly, collisions approximately.

:::start
plain: Water flows between two lakes through a small pond with whirlpools. The two channels are simple. The pond is where things happen. You only need a careful account of the pond: how much flows in, how much out, and what the whirlpools do. In and out must balance.
can: use the Meir–Wingreen formula
can: run a self-consistent Born calculation with a phonon
can: explain Coulomb blockade steps
words: Meir–Wingreen formula, self-consistent Born approximation, inelastic tunnelling spectroscopy, Coulomb blockade, current conservation, dephasing, Büttiker probe
:::

## 27.1 The current

From $I_L=-e\langle\dot N_L\rangle$ and Langreth's rules (Meir and Wingreen, 1992):

$$I_L=\frac{e}{h}\int\dd\omega\operatorname{Tr}\left[\Sigma_L^<G^>-\Sigma_L^>G^<\right],\qquad\Sigma_L^<=\ii f_L\Gamma_L,\ \ \Sigma_L^>=-\ii(1-f_L)\Gamma_L .$$

In from the lead times empty states, minus out. (One spin.) Without interaction, $G^<=G^R(\Sigma_L^<+\Sigma_R^<)G^A$ gives Landauer's $T=\operatorname{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ of module 7. If $\Gamma_L=\lambda\Gamma_R$:

$$I=\frac eh\int\dd\omega\,[f_L-f_R]\operatorname{Tr}\left[\frac{\Gamma_L\Gamma_R}{\Gamma_L+\Gamma_R}\,2\pi A(\omega)\right],$$

with interaction only in $A$.

| | |
|---|---|
| **Scenario** | interacting region + free leads, steady state |
| **Equations** | $G^R=[\omega-H-\Sigma_L^R-\Sigma_R^R-\Sigma_{int}^R]^{-1}$, $\ G^{<}=G^R[\Sigma_L^<+\Sigma_R^<+\Sigma_{int}^<]G^A$ |
| **Loop** | $\Sigma_{int}[G]\to G\to\Sigma_{int}$, plus Poisson equation for the charge |
| **Test** | $I_L+I_R=0$ |

## 27.2 Phonons in the junction

A local vibration $\Omega$, coupling $g$, in equilibrium with occupation $b$. SCBA on the contour, with Langreth's product rules:

$$\Sigma^{\gtrless}(\omega)=g^2\left[(b+1)\,G^{\gtrless}(\omega\mp\Omega)\ +b\,G^{\gtrless}(\omega\pm\Omega)\right]$$

(upper sign for $>$). $\Sigma^R$ follows from $\Sigma^R-\Sigma^A=\Sigma^>-\Sigma^<$ by Kramers–Kronig. Reading $\Sigma^<$: an electron *arrives* at $\omega$ from $\omega+\Omega$ by emitting a phonon.

At bias $eV>\hbar\Omega$ a new channel opens. In **tunnelling** ($T\ll1$) conductance steps *up* at $\hbar\Omega/e$. In a good contact ($T\approx1$) it steps *down*, since the extra process scatters electrons back. The border lies at $T=\frac12$ in the simplest one-level model. $\dd^2I/\dd V^2$ shows peaks: **inelastic electron tunnelling spectroscopy**, the fingerprint of molecules in junctions.

:::exercise Phonon self-energy on a grid
Write `sbar(Gl, Gg, g, m, b)` that returns $\Sigma^<,\Sigma^>$ for arrays on a grid where $\Omega$ equals `m` grid steps (outside the grid use 0).

```python starter
import numpy as np

def sbar(Gl, Gg, g, m, b):
    return g**2 * Gl, g**2 * Gg
```

```python solution
import numpy as np

def shift(x, m):                                       # returns x(w + m)
    y = np.zeros_like(x)
    if m > 0: y[:-m] = x[m:]
    elif m < 0: y[-m:] = x[:m]
    else: y[:] = x
    return y

def sbar(Gl, Gg, g, m, b):
    return (g**2 * ((b + 1) * shift(Gl, m) + b * shift(Gl, -m)),
            g**2 * ((b + 1) * shift(Gg, -m) + b * shift(Gg, m)))
```

```python tests
import numpy as np
w = np.arange(-400, 401) * 0.01
Gl, Gg = 1j * np.exp(-(w + 0.5) ** 2 * 40), -1j * np.exp(-(w - 0.5) ** 2 * 40)
Sl, Sg = sbar(Gl, Gg, 0.3, 30, 0.2)
check_close(w[np.argmax(abs(Sl))], -0.8, "in-scattering after emission: 0.3 below", tol=0.011)
check_close(w[np.argmax(abs(Sg))], 0.8, "out-scattering needs 0.3 more", tol=0.011)
check_close(np.sum(Sl * Gg - Sg * Gl), 0, "what is lost at one energy appears at another", tol=1e-9)
```

**Line by line.**

- The last test is **current conservation**: $\int[\Sigma^<G^>-\Sigma^>G^<]=0$ because each process $\omega+\Omega\to\omega$ is counted once as gain, once as loss.
- It holds only when $\Sigma$ is made from the *same* $G$ as in the test.
:::

:::quiz single
A junction with transmission 0.95 shows conductance steps *down* at certain voltages. These voltages give
- [ ] the superconducting gap
- [x] vibration energies of the junction
- [ ] the work function
- [ ] the Fermi energy
> Above threshold electrons can lose energy to a vibration, and in a nearly perfect channel this mostly scatters them back.
:::

## 27.3 Coulomb blockade

A small dot with charging energy $U\gg\Gamma,T$ passes electrons one by one. Weak-coupling diagrams in $U$ fail. The equation of motion with decoupling of the leads (module 23) gives

$$G^R_\sigma(\omega)=\frac{1-n_{\bar\sigma}}{\omega-\epsilon_d+\ii\Gamma/2}+\frac{n_{\bar\sigma}}{\omega-\epsilon_d-U+\ii\Gamma/2},$$

with $n$ found self-consistently from $G^<$. Conductance peaks at $\epsilon_d=\mu$ and $\epsilon_d+U=\mu$, a blocked region between them. With bias: Coulomb diamonds. Below $T_K$ the blocked valley with odd electron number fills up to $2e^2/h$ (Kondo effect, module 20), which this decoupling misses.

:::widget blockade
:::

:::exercise Self-consistent occupation
At $T\to0$, zero bias, symmetric leads (total $\Gamma$): $n_\sigma=(1-n_{\bar\sigma})\,p(\epsilon_d)+n_{\bar\sigma}\,p(\epsilon_d+U)$ with $p(x)=\frac12-\frac1\pi\arctan\frac{x}{\Gamma/2}$. Write `conductance(ed, U, Gamma)` in units $2e^2/h$: $G=\frac{\Gamma}{4}\,2\pi A(0)$ per spin with $n_\up=n_\dn$.

```python starter
import numpy as np

def conductance(ed, U, Gamma):
    return (Gamma / 2) ** 2 / (ed**2 + (Gamma / 2) ** 2)
```

```python solution
import numpy as np

def conductance(ed, U, Gamma):
    p = lambda x: 0.5 - np.arctan(2 * x / Gamma) / np.pi
    n = p(ed) / (1 + p(ed) - p(ed + U))
    A = lambda x: Gamma / 2 / np.pi / (x**2 + Gamma**2 / 4)
    return Gamma / 4 * 2 * np.pi * ((1 - n) * A(ed) + n * A(ed + U))
```

```python tests
import numpy as np
check_close(conductance(0.0, 0.0, 0.1), 1.0, "no interaction, on resonance: perfect", tol=1e-9)
check(conductance(-0.5, 1.0, 0.02) < 0.01, "middle of the valley: blocked")
check_close(conductance(0.0, 1e6, 1e-3), 2 / 3, "large U on resonance: 2/3", tol=1e-2)
check_close(conductance(-0.2, 1.0, 0.05), conductance(-0.8, 1.0, 0.05), "particle-hole symmetry", tol=1e-9)
```

**Line by line.**

- The linear equation for $n$ is solved by hand.
- On resonance at large $U$ $n_{\bar\sigma}=\frac13$: empty, up and down are equally likely, and double is forbidden. The reduction to $\frac23$ is a many-body effect. (At $T\to0$ the true answer includes Kondo correlations.)
:::

:::quiz single
In an NEGF calculation with second-Born electron–electron collisions you find $I_L=1.00$ and $I_R=-0.93$. What's wrong?
- [x] The self-energy isn't converged self-consistently or the approximation isn't conserving
- [ ] Nothing, 7 % leaks into the environment
- [ ] The bias is too small
- [ ] The leads have different temperature
> Electron–electron and electron–phonon collisions conserve charge. A difference is always a numerical or conceptual error. It's the best convergence test available.
:::

:::quiz single
In the Coulomb diamond picture, what sets the height of a diamond on the bias axis?
- [x] The energy to add one more electron
- [ ] The tunnel resistance
- [ ] The temperature
- [ ] The magnetic field
> The blockade ends when the bias supplies the addition energy, $U$ plus the level spacing.
:::

## 27.4 Dephasing

If you only want to destroy phase coherence, use a momentum-conserving or momentum-relaxing phenomenological $\Sigma^{R,<}=D\cdot G^{R,<}$ (elastic, SCBA with zero frequency), or **Büttiker probes**: fictitious leads whose chemical potentials are adjusted so that their current vanishes. Both turn a ballistic conductor with $G\propto L^0$ into an Ohmic one, $G\propto1/L$.

## 27.5 First-principles codes

DFT-NEGF programs calculate $H$ from the density, $\rho=\frac{1}{2\pi\ii}\int G^<\dd\omega$ (equilibrium part on a complex contour, bias window on the real axis), and iterate with Poisson's equation. Collisions, where included, enter by $\Sigma_{int}$, usually with $GW$, SCBA for phonons, or special thermal displacements. Mean-field level positions of DFT often overestimate currents through molecules by 10 to 100 times; GW-type corrections (a scissor shift with image charges) help.

:::quiz multi
Which of these conductances can the non-interacting Landauer formula describe, with a suitable effective Hamiltonian?
- [x] A gold atomic contact
- [x] A tunnel junction at low bias and low temperature
- [ ] The conductance step at $\hbar\Omega/e$
- [ ] The full temperature dependence of a Kondo dot
> At $T=0$ and zero bias even an interacting Fermi liquid scatters elastically at $E_F$. Inelastic processes appear at finite energy.
:::

## This module on one page

- $I_L=\frac eh\int\operatorname{Tr}[\Sigma_L^<G^>-\Sigma_L^>G^<]$.
- $\Sigma$'s add: leads exact, interaction approximate and self-consistent.
- Phonons: $\Sigma^{\gtrless}\propto(b+1)G^{\gtrless}(\omega\mp\Omega)+bG^{\gtrless}(\omega\pm\Omega)$; steps at $\hbar\Omega/e$.
- Coulomb blockade: two poles with weights $1-n$ and $n$.
- Always test $I_L=-I_R$.

| Common mistake | Better |
|---|---|
| Lowest-order Σ from $G_0$ in a current | Iterate, or use a consistent expansion of the *current* |
| Landauer with an inelastic $T$ | Use Meir–Wingreen |

## Challenge questions

**1.** Show that for $U=0$ the proportional-coupling formula is Landauer's.

:::answer
$2\pi A=G^R\Gamma G^A$ with $\Gamma=\Gamma_L+\Gamma_R$. One level: $\frac{\Gamma_L\Gamma_R}{\Gamma}\cdot|G|^2\Gamma=\Gamma_L\Gamma_R|G|^2=T$.
:::

**2.** Why do conductance steps from phonons have a width of $5.4\,k_BT/e$?

:::answer
Two Fermi functions are involved, initial and final state. The step in $\dd I/\dd V$ is their convolution; its derivative, the peak in $\dd^2I/\dd V^2$, has the full width $5.4k_BT$, about 2.5 meV at 5.4 K. So molecular spectra are taken at 4 K.
:::

## Plan your project: inelastic tunnelling

One level $\epsilon_0$, symmetric wide leads $\Gamma_L=\Gamma_R=0.5$, vibration $\Omega=0.1$, $g=0.03$, $T=0.004$. Compute $I(V)$ with SCBA for $\epsilon_0=0$ (transmission 1) and $\epsilon_0=2$ (tunnelling). Print the conductance below and above the threshold, and test current conservation, also for the one-shot Born version at strong coupling.

**Plan before you code.** Grid with $\Omega$ a multiple of the step. Fourier-free: $\Sigma^R=\frac12(\Sigma^>-\Sigma^<)$ + real part by Kramers–Kronig matrix.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

dw = 0.004; W = 6.0
w = np.arange(-round(W / dw), round(W / dw) + 1) * dw
M = len(w); i = np.arange(M); odd = (i[:, None] - i) % 2 == 1
K = np.zeros((M, M)); K[odd] = 2 / np.pi / (i - i[:, None])[odd]          # Kramers-Kronig as a matrix
GL = GR_ = 0.5; Om = 0.1; m = round(Om / dw); T = 0.004
b = 1 / np.expm1(Om / T)
f = lambda x: 0.5 * (1 - np.tanh(x / 2 / T))

def shift(x, k):
    y = np.zeros_like(x)
    if k > 0: y[:-k] = x[k:]
    else: y[-k:] = x[:k]
    return y

def current(V, e0, g, loops=200):
    fL, fR = f(w - V / 2), f(w + V / 2)
    Ll, Lg = 1j * GL * fL, -1j * GL * (1 - fL)
    Rl, Rg = 1j * GR_ * fR, -1j * GR_ * (1 - fR)
    Sl = Sg = np.zeros(M, complex)
    SR = np.zeros(M, complex)
    for k in range(loops):
        G = 1 / (w - e0 + 0.5j * (GL + GR_) - SR)
        gl, gg = abs(G) ** 2 * (Ll + Rl + Sl), abs(G) ** 2 * (Lg + Rg + Sg)
        IL = np.sum(Ll * gg - Lg * gl).real * dw / (2 * np.pi)             # in units e/hbar; T = 1 gives dI/dV = 1/2 pi
        IR = np.sum(Rl * gg - Rg * gl).real * dw / (2 * np.pi)
        nl = g * g * ((b + 1) * shift(gl, m) + b * shift(gl, -m))
        ng = g * g * ((b + 1) * shift(gg, -m) + b * shift(gg, m))
        if np.max(abs(nl - Sl)) + np.max(abs(ng - Sg)) < 1e-11: break
        Sl, Sg = nl, ng
        im = ((Sg - Sl) / 2j).real                                         # Im Sigma^R
        SR = K @ im + 1j * im
    return IL * 2 * np.pi, IR * 2 * np.pi

print("conductance dI/dV in units e^2/h (one spin)")
print("  level   transmission   below threshold   above threshold    change")
for e0 in (0.0, 0.3, 0.5, 0.8, 2.0):
    g = 0.03
    cond = lambda V: (current(V + 0.004, e0, g)[0] - current(V - 0.004, e0, g)[0]) / 0.008
    a, c = cond(0.05), cond(0.15)
    a0 = lambda V: (current(V + 0.004, e0, 0.0)[0] - current(V - 0.004, e0, 0.0)[0]) / 0.008
    da = (c - a) - (a0(0.15) - a0(0.05))                                   # remove the smooth elastic part
    print(f"  {e0:4.1f}       {0.25/(e0**2+0.25):6.3f}          {a:7.4f}           {c:7.4f}         {da:+.5f}")
print("\ncurrent conservation at V = 1, level at 0.3, strong coupling g = 0.4")
for name, n in (("first iteration with phonons", 2), ("5 iterations", 5), ("converged", 400)):
    IL, IR = current(1.0, 0.3, 0.4, n)
    print(f"  {name:30s} I_L = {IL:.5f}   -I_R = {-IR:.5f}   difference {IL+IR:+.1e}")
```

The program prints:

```text
conductance dI/dV in units e^2/h (one spin)
  level   transmission   below threshold   above threshold    change
   0.0        1.000           0.9972            0.9745         -0.00321
   0.3        0.735           0.7361            0.7355         -0.00095
   0.5        0.500           0.5013            0.5062         -0.00002
   0.8        0.281           0.2816            0.2847         +0.00013
   2.0        0.059           0.0589            0.0591         +0.00001

current conservation at V = 1, level at 0.3, strong coupling g = 0.4
  first iteration with phonons   I_L = 0.59708   -I_R = 0.60419   difference -7.1e-03
  5 iterations                   I_L = 0.61119   -I_R = 0.61130   difference -1.0e-04
  converged                      I_L = 0.61100   -I_R = 0.61100   difference -1.5e-14
```

**Line by line.**

- `K` maps $\Im\Sigma$ to $\Re\Sigma$. The grid must extend well beyond all structures.
- $G^{\lessgtr}=|G|^2\Sigma^{\lessgtr}$ is the Keldysh equation for one level.
- At the threshold the conductance falls for high transmission and rises in the tunnelling regime, with the sign change near transmission ½.
- The elastic conductance also changes smoothly with bias as the window moves over the level. The last column has this part removed.
- One iteration violates charge conservation, by 1 % at this coupling. In the converged solution $I_L=-I_R$ to many digits. This isn't luck but the consequence of $\Sigma=\delta\Phi/\delta G$.
:::

**Going further.** Let the phonon heat up: compute its occupation from the balance of emission and absorption.

## The research frontier

NEGF with $GW$ and electron–phonon self-energies for devices with ten thousands of atoms runs on exascale computers (Gordon Bell prizes of recent years). Machine-learned Hamiltonians and self-energies aim at the same on small clusters.

**Read next.** Module 28: the same physics in real time.

## Sixteen books, one chapter

:::merge
all: Current through an interacting region follows from G^< and G^>, with leads and collisions as additive self-energies.
bruus 7:27.1; 10:27.1,27.3 | explains Landauer, Coulomb blockade and cotunnelling, and the Kondo effect in dots.
mahan 3:27.1; 9:27.2 | gives the basics of tunnelling and non-equilibrium.
stefanucci 6:27.1; 9:27.1; 16:27.2; 12:27.1 | derives time-dependent currents, conservation laws and boson scattering.
coleman 9:27.2 | treats inelastic tunnelling as spectroscopy.
economou 8:27.1 | connects conductance with transmission.
altland 12:27.4 | studies full counting statistics and noise.
martin 21:27.5 | places transport among combinations of Green's function methods.
differ: Current sign, spin factor 2, Γ as full width (here) or half.
:::

**Further reading on this topic**

:::books
haug | Chapters on mesoscopic transport | The derivation with applications
stefanucci | Chapters 6, 9 and 16 | Time-dependent transport and phonons
:::
