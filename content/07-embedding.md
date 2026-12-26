---
title: "Leads and Baths: Embedding Self-Energies"
part: Part II · Self-Energies, One by One
focus: ★★★ Core
time: 6 h
summary: The self-energy that needs no approximation. Scenario, diagram and formula; the wide-band limit and beyond; level shift, width and bound states; several leads and matrix form; transmission from the self-energy; hybridisation in the Anderson model; electric contacts in real calculations; and equilibrium occupation. Project - a molecule between two leads, with its transmission.
tag: Scenario 1. A small system touches a large one, and the large one enters only through Σ = V g V†.
first: 1,2,3,4
---

We start the tour of scenarios with the easiest: an atom on a surface, a molecule between electrodes, a quantum dot with leads, or one site of a lattice seen from outside. The rest of the world is large but free of interaction. Then the self-energy is *exact*.

:::start
plain: A room with a door behaves differently from a closed room: sound leaks out. If you only care about the room, you don't need a plan of the building. You need to know how sound leaves and returns through the door.
can: calculate the self-energy of any non-interacting environment
can: read shift and width from it
can: compute transmission through a small system
words: embedding self-energy, hybridisation function, wide-band limit, line width, transmission, Landauer formula, bound state in the gap
:::

## 7.1 The recipe

| | |
|---|---|
| **Scenario** | system $S$ coupled by $V$ to a non-interacting environment |
| **Diagram** | the electron leaves, moves in the environment, returns |
| **Self-energy** | $\Sigma(\omega)=V\,g(\omega)\,V^\dagger=\sum_k\frac{\lvert V_k\rvert^2}{\omega-\epsilon_k+\ii0^+}$ |
| **Valid** | always (exact), also if $S$ itself is interacting |
| **Cost** | the surface Green's function $g$ of the environment, by decimation |

:::feyn One visit to the lead. Dyson's equation sums all repeated visits.
g 0 0 1.4 0 d
. 1.4 0
G 1.4 0 3.6 0 -0.5 lead
. 3.6 0
g 3.6 0 5 0 d
:::

Only the *first* site of the lead that touches $S$ matters: $g$ is the function of that surface site with the lead cut off.

:::quiz single
The self-energy of a lead is exact even if the molecule is strongly interacting. Why?
- [x] The lead's electrons are free, so eliminating them is linear algebra
- [ ] Only the wide-band limit is exact
- [ ] The coupling is weak
- [ ] Leads are large
> Free environments can be integrated out exactly. The interaction in the molecule gives a separate self-energy.
:::

## 7.2 Shift and width

Write $\Sigma=\Lambda(\omega)-\frac\ii2\Gamma(\omega)$ with

$$\Gamma(\omega)=2\pi\sum_k|V_k|^2\delta(\omega-\epsilon_k)=2\pi V^2\rho_{\rm lead}(\omega),\qquad\Lambda=\text{Kramers–Kronig partner}.$$

$\Gamma$ is Fermi's golden rule. If the lead has a constant density of states over a wide band, then $\Gamma$ is constant and $\Lambda\approx0$: the **wide-band limit**, a Lorentzian. In general:

- **Outside the band** $\Gamma=0$. A solution of $\omega=\epsilon_d+\Lambda(\omega)$ there is a sharp state bound at the contact.
- **Near a band edge** the line shape is distorted.
- **Strong coupling** splits the level into bonding and antibonding states with the surface.

:::widget lead
:::

:::exercise The level in a semicircular band
Write `dos_level(w, ed, V)` for a level coupled to the end of a semi-infinite chain with half bandwidth 1 (`mb.bethe`), and `bound_weight(ed, V)` returning the total weight of bound states above the band, $Z=[1-\Lambda'(E)]^{-1}$ (0 if none).

```python starter
import numpy as np, mb

def dos_level(w, ed, V, eta=1e-4):
    G = np.pi * V**2 * 2 / np.pi
    return G / np.pi / ((w - ed) ** 2 + G**2)

def bound_weight(ed, V):
    return 0.0
```

```python solution
import numpy as np, mb

def dos_level(w, ed, V, eta=1e-4):
    z = np.asarray(w) + 1j * eta
    return -(1 / (z - ed - V**2 * mb.bethe(z))).imag / np.pi

def bound_weight(ed, V):
    L = lambda x: V**2 * 2 * (x - np.sqrt(x**2 - 1))
    f = lambda x: x - ed - L(x)
    if f(1.0) >= 0:
        return 0.0                                   # f grows with x: no root above the band
    lo, hi = 1.0, 10.0 + abs(ed) + 2 * V**2
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    x = lo
    return 1 / (1 - V**2 * 2 * (1 - x / np.sqrt(x**2 - 1)))
```

```python tests
import numpy as np
w = np.linspace(-1, 1, 20001)
inside = np.sum(dos_level(w, 0.4, 0.9)) * (w[1] - w[0])
b = bound_weight(0.4, 0.9); lower = bound_weight(-0.4, 0.9)
check(b > 0.2, "strong coupling pulls out a bound state above the band")
check_close(inside + b + lower, 1, "band part + bound states = 1", tol=5e-3)
check(bound_weight(0.0, 0.3) == 0, "weak coupling: no bound state")
check_close(np.max(dos_level(w, 0.0, 0.1)), 1 / (np.pi * 0.02), "weak coupling: Lorentzian with Gamma/2 = 2 V^2", tol=0.1)
```

**Line by line.**

- `lower` uses the mirror symmetry of the band: a state below for $\epsilon_d$ is one above for $-\epsilon_d$.
- Weight in the continuum plus weight in bound states is always 1.
- The starter's Lorentzian has no knowledge of the band edges, so it misses the bound states.
:::

## 7.3 Many orbitals and several leads

For a molecule with Hamiltonian matrix $H_S$ and leads $L,R$:

$$G(\omega)=\left[\omega-H_S-\Sigma_L(\omega)-\Sigma_R(\omega)\right]^{-1},\qquad\Gamma_\alpha=\ii(\Sigma_\alpha-\Sigma_\alpha^\dagger).$$

Self-energies of independent environments **add**. $\Sigma_\alpha$ is non-zero only on orbitals that touch the lead.

## 7.4 Transmission

An electron enters from $L$ and leaves to $R$. The probability is the **Caroli formula**

$$\boxed{\;T(\omega)=\operatorname{Tr}\left[\Gamma_LG\Gamma_RG^\dagger\right]\;}\qquad I=\frac{2e}{h}\int T(\omega)\,[f_L(\omega)-f_R(\omega)]\,\dd\omega .$$

At resonance with equal coupling $T=1$, whatever the coupling strength. For a single level:

$$T=\frac{\Gamma_L\Gamma_R}{(\omega-\epsilon_d-\Lambda)^2+(\Gamma_L+\Gamma_R)^2/4}.$$

This formula is behind all first-principles transport codes (TranSIESTA, SMEAGOL, QuantumATK, NanoDCAL). With *interaction* in the molecule it changes (module 27).

:::quiz single
A level is coupled with $\Gamma_L=1$ meV and $\Gamma_R=99$ meV. What is the peak transmission?
- [ ] 1
- [ ] 0.5
- [x] About 0.04
- [ ] 0.0001
> $4\Gamma_L\Gamma_R/(\Gamma_L+\Gamma_R)^2=4\cdot99/10^4=0.0396$. Unequal contacts reflect. The *width* is 100 meV, set by the stronger contact.
:::

:::quiz single
A symmetric single level at resonance transmits perfectly even with very weak coupling. How?
- [ ] Tunnelling is always perfect
- [x] Waves reflected at both contacts build up inside and cancel the reflection
- [ ] The level gets charged
- [ ] Weak coupling means no scattering
> It's the same as a Fabry–Pérot resonator with two equal mirrors. Weak coupling only makes the resonance narrow.
:::

## 7.5 Anderson's hybridisation

In the Anderson impurity model the bath enters through the same function, now called the **hybridisation** $\Delta(\omega)$. With $U$ on the impurity,

$$G_d(\omega)=\frac1{\omega-\epsilon_d-\Delta(\omega)-\Sigma_U(\omega)} .$$

The two self-energies have different origins: $\Delta$ is exact and known, $\Sigma_U$ is the hard part (module 20). Note that $\Sigma_U$ is itself a functional of $\Delta$. In DMFT (module 21) one turns the logic around and *determines* $\Delta$ so that the impurity represents a lattice site.

## 7.6 Occupation

In equilibrium the occupation is $n_d=\int f(\omega)A_d(\omega)\,\dd\omega$. For a wide band

$$n_d=\frac12-\frac1\pi\arctan\frac{\epsilon_d-\mu}{\Gamma/2}\quad(T=0),$$

a smooth function: quantum fluctuations of charge between level and lead. The phase of $G$ gives an exact and general statement, **Friedel's sum rule**: the charge displaced by the impurity is $\frac1\pi$ times the scattering phase shift at the Fermi level.

:::exercise Friedel at work
For a level with $\Gamma=0.1$ in a wide band, write `charge(ed, Gamma)` from the integral and `phase(ed, Gamma)` $=1+\frac1\pi\arg G(\omega=0)$, so that a deep level gives 1.

```python starter
import numpy as np

def charge(ed, Gamma):
    return 1.0 if ed < 0 else 0.0

def phase(ed, Gamma):
    return 0.0
```

```python solution
import numpy as np

def charge(ed, Gamma):
    return 0.5 - np.arctan(ed / (Gamma / 2)) / np.pi

def phase(ed, Gamma):
    G = 1 / (-ed + 1j * Gamma / 2)
    return 1 + np.angle(G) / np.pi                     # angle(G) runs from 0 (deep level) to -pi (empty)
```

```python tests
import numpy as np
for e in (-0.3, -0.02, 0.0, 0.05, 1.0):
    check_close(charge(e, 0.1), phase(e, 0.1), f"charge = phase shift / pi at ed = {e}", tol=1e-9)
w = np.linspace(-400, 0, 4000001); A = 0.05 / np.pi / ((w + 0.02) ** 2 + 0.0025)
check_close(np.sum(A) * (w[1] - w[0]), charge(-0.02, 0.1), "direct integral", tol=1e-3)
```

**Line by line.**

- $G^{-1}=-\epsilon_d+\ii\Gamma/2$ at $\omega=0$. Its phase runs from 0 (deep level) to $\pi$ (empty).
- The sum rule stays true with interaction if $\epsilon_d$ is replaced by $\epsilon_d+\Re\Sigma_U(0)$ and $\Im\Sigma_U(0)=0$. This fixes the height of the Kondo peak in module 20.
:::

## This module on one page

- $\Sigma=VgV^\dagger$: exact for any free environment. Contributions of leads add.
- $\Gamma=2\pi V^2\rho$: golden rule. $\Lambda$: level shift.
- $T=\operatorname{Tr}[\Gamma_LG\Gamma_RG^\dagger]$.
- With $U$: $G_d=[\omega-\epsilon_d-\Delta-\Sigma_U]^{-1}$.
- Friedel: charge = phase shift$/\pi$.

| Common mistake | Better |
|---|---|
| $\Gamma$ or $\Gamma/2$ or $\pi V^2\rho$ in the Lorentzian? | $\Sigma=-\ii\Gamma/2$ with $\Gamma=2\pi V^2\rho$ (full width) |
| Bulk $\rho$ for the lead | Use the *surface* function of the cut lead |

## Challenge questions

**1.** Two levels couple with equal strength to the same site of a lead. What is special?

:::answer
$\Sigma$ is a $2\times2$ matrix with all entries equal to $s=V^2g$. If the levels are degenerate, the antisymmetric combination has $\Sigma=0$: it doesn't couple at all and stays sharp (a "dark" or bound state in the continuum). The symmetric one has $2s$. With a small splitting this gives Fano line shapes and very narrow resonances. Neglecting the off-diagonal elements would be a serious error.
:::

**2.** How does an embedding self-energy depend on temperature?

:::answer
Not at all, for a free environment: $g$ is a one-particle function. Temperature enters only in the occupations. This is a clear difference from self-energies due to interaction, which contain Fermi and Bose functions.
:::

## Plan your project: a molecule between leads

Compute $T(E)$ of a benzene-like ring with six sites between two chains, for *para* and *meta* contacts. See destructive interference. Then dephase the electrons with a small imaginary self-energy on each site and watch the zero fill up.

**Plan before you code.** $H_S$: ring with hopping $-1$. Leads: semi-infinite chains with hopping $-2$, coupling $V=0.5$. Surface function from module 2.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

t_lead, V = 2.0, 0.5
ring = np.zeros((6, 6))
for i in range(6):
    ring[i, (i + 1) % 6] = ring[(i + 1) % 6, i] = -1.0

def surface(z):                                         # end site of a chain with hopping t_lead
    s = np.sqrt(z - 2 * t_lead) * np.sqrt(z + 2 * t_lead)
    return (z - s) / (2 * t_lead**2)

def transmission(E, right, dephase=0.0, eta=1e-9):
    z = E + 1j * eta
    SL, SR = np.zeros((6, 6), complex), np.zeros((6, 6), complex)
    SL[0, 0] = SR[right, right] = V**2 * surface(z)
    G = np.linalg.inv(z * np.eye(6) - ring - SL - SR + 1j * dephase * np.eye(6))
    GL, GR = 1j * (SL - SL.conj().T), 1j * (SR - SR.conj().T)
    return np.trace(GL @ G @ GR @ G.conj().T).real, G

print("   E     para (1,4)    meta (1,3)")
for E in (-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0):
    print(f"{E:5.1f}   {transmission(E, 3)[0]:10.5f}   {transmission(E, 2)[0]:10.2e}")
E = np.linspace(-2.5, 2.5, 5001)
for name, r in (("para", 3), ("meta", 2)):
    T = np.array([transmission(e, r)[0] for e in E])
    peaks = [(round(float(E[i]), 2), round(float(T[i]), 3)) for i in range(1, 5000) if T[i] > T[i-1] and T[i] > T[i+1] and T[i] > 0.05]
    print(name, "peaks (energy, height):", peaks)

print("\ndephasing   direct transmission at E = 0 (meta)")
for d in (0.0, 0.01, 0.05, 0.2):
    print(f"{d:7.2f}      {transmission(0.0, 2, d)[0]:.2e}")
G = transmission(0.0, 3)[1]
S = G @ (1j * (np.linalg.inv(G) - np.linalg.inv(G).conj().T))
A = 1j * (G - G.conj().T)
print("identity G (Gamma_L + Gamma_R) G^+ = A holds:", np.allclose(-S @ G.conj().T, A))
```

The program prints:

```text
   E     para (1,4)    meta (1,3)
 -2.0      0.81964     8.12e-01
 -1.5      0.04808     2.73e-02
 -1.0      0.93750     9.60e-16
 -0.5      0.02953     1.87e-03
  0.0      0.01550     3.91e-21
  0.5      0.02953     1.87e-03
  1.0      0.93750     9.60e-16
para peaks (energy, height): [(-2.02, 1.0), (-1.02, 1.0), (1.02, 1.0), (2.02, 1.0)]
meta peaks (energy, height): [(-2.02, 1.0), (-1.04, 0.415), (-0.96, 0.15), (0.96, 0.15), (1.04, 0.415), (2.02, 1.0)]

dephasing   direct transmission at E = 0 (meta)
   0.00      3.91e-21
   0.01      3.89e-07
   0.05      9.53e-06
   0.20      1.32e-04
identity G (Gamma_L + Gamma_R) G^+ = A holds: True
```

**Line by line.**

- `SL` and `SR` have one non-zero element each: only the contacted atoms feel the leads.
- *Para*: two equal ways around the ring interfere constructively. *Meta*: the paths differ and cancel exactly at $E=0$, the middle of the gap, and again in the middle of the split resonance at $E=\pm1$. Chemists know this as cross-conjugation.
- An imaginary self-energy on every site takes electrons out of the coherent beam. The perfect zero disappears. (A complete theory puts those electrons back in, incoherently: Büttiker probes or the SCBA of module 27.)
- The last line checks $A=G\Gamma G^\dagger$, the identity on which the transmission formula rests. Use it as a test in every NEGF program.
:::

**Going further.** Replace the ring by a chain of 20 sites with random energies and see localisation: $T$ falls exponentially with length.

## The research frontier

Transport through single molecules, atomic wires and 2D junctions is computed routinely with this self-energy on top of density-functional theory. Machine-learned self-energies of leads and Hamiltonians cut the cost by orders of magnitude.

**Read next.** Module 8: when the obstacles are random.

## Sixteen books, one chapter

:::merge
all: Integrating out a free environment gives an exact, energy-dependent self-energy with shift and width.
mahan 4:7.1,7.2 | solves the localised level in the continuum as an exact model.
bruus 7:7.4; 9:7.5; 10:7.3 | covers mesoscopic transport, then the level with leads and its hybridisation.
economou 6:7.2; 8:7.4 | links resonances with conductivity formulas.
stefanucci 2:7.5; 6:7.4; 9:7.3 | has embedding built into the theory from the first chapters, including time dependence.
martin 18:7.5 | uses the hybridisation function as input for impurity solvers.
coleman 16:7.2 | introduces the resonant level as the first step to local moments.
differ: The letter and the factor of two. Δ, Γ or Γ/2 is the half width in different books. Check with the golden rule.
:::

**Further reading on this topic**

:::books
bruus | Chapters 7 and 10 | Mesoscopic transport
haug | Part on transport | The formulas with full derivation
:::
