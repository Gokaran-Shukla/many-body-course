---
title: "Interacting Bosons and Magnons"
part: Part VI · Fields, Bosons and Flows
focus: ★★ Important
time: 7 h
summary: Self-energies when particles condense. Bose condensation and the condensate as a classical field; Bogoliubov's theory; normal and anomalous self-energies; the Hugenholtz–Pines theorem and gapless sound; depletion and the Lee–Huang–Yang energy; damping by phonon decay; helium-4 and Feynman's relation; spin waves as interacting bosons; and the Mott state of bosons. Project - Bogoliubov theory against exact diagonalisation.
tag: Scenario 18. Particles come out of a condensate and go back into it. Σ₁₁ and Σ₁₂.
first: 1,2,4,5
---

Bosons may all sit in one state. This condensate acts as a reservoir: two particles can jump out together or fall back. So there are again two kinds of propagators, as in superconductors, and one theorem that keeps the spectrum gapless.

:::start
plain: In a choir where everyone sings the same note, one singer who tries another note is heard at once, and drags others along. What travels through the choir is a wave of the whole, not a single voice.
can: derive Bogoliubov's spectrum
can: write and check the self-energies of a condensate
can: treat magnons as bosons
words: Bose–Einstein condensate, Bogoliubov transformation, anomalous self-energy, Hugenholtz–Pines theorem, quantum depletion, spin wave, Bose–Hubbard model, Beliaev damping
:::

## 30.1 The condensate as a field

Below $T_c$ replace $b_0\to\sqrt{N_0}$. In $\frac{g}{2V}\sum b^\dagger b^\dagger bb$ keep terms with at least two condensate operators:

$$H=\frac{gN^2}{2V}+\sum_{\mathbf k\ne0}\left[(\epsilon_{\mathbf k}+gn)\,b^\dagger_{\mathbf k}b_{\mathbf k}+\frac{gn}2\left(b^\dagger_{\mathbf k}b^\dagger_{-\mathbf k}+\text{h.c.}\right)\right],\qquad g=\frac{4\pi\hbar^2a}{m}.$$

A Bogoliubov transformation gives

$$E_{\mathbf k}=\sqrt{\epsilon_{\mathbf k}(\epsilon_{\mathbf k}+2gn)}:\qquad\text{sound }E=\hbar ck,\ c=\sqrt{gn/m}\text{ at small }k,\quad\text{particles }\epsilon_{\mathbf k}+gn\text{ at large }k .$$

A linear spectrum means **superfluidity**: an obstacle slower than $c$ can't create excitations (Landau).

:::widget bogo
:::

:::quiz single
Why does a small obstacle move without friction through a condensate at low speed?
- [ ] The atoms don't interact
- [ ] Temperature is zero
- [ ] It has no mass
- [x] Creating a sound wave needs a speed of at least $c$
> Landau's criterion: energy and momentum conservation can't both be fulfilled below the critical velocity.
:::

## 30.2 Self-energies

With $\Psi=(b_{\mathbf k},b^\dagger_{-\mathbf k})$ Dyson's equation is again a $2\times2$ matrix (Beliaev, 1958):

$$G^{-1}=\begin{pmatrix}\omega-\epsilon_{\mathbf k}+\mu-\Sigma_{11}(k)&-\Sigma_{12}(k)\\-\Sigma_{12}(k)&-\omega-\epsilon_{\mathbf k}+\mu-\Sigma_{11}(-k)\end{pmatrix}.$$

| | |
|---|---|
| **Scenario** | condensed bosons, weak repulsion |
| **Diagrams** | lines that end in the condensate (zigzag) |
| **First order** | $\Sigma_{11}=2gn_0$, $\ \Sigma_{12}=gn_0$, $\ \mu=gn_0$ |
| **Valid** | $na^3\ll1$ |

**Hugenholtz–Pines**: exactly, to all orders, $\mu=\Sigma_{11}(0)-\Sigma_{12}(0)$. This guarantees a pole at $\omega=0,k=0$: the Goldstone mode of the broken phase symmetry. An approximation either obeys it (*gapless*) or is $\Phi$-derivable (*conserving*), and simple ones can't be both (Hohenberg and Martin). Full Hartree–Fock–Bogoliubov, for instance, has a false gap.

:::exercise Beliaev's matrix
Write `spectrum(eps, S11, S12, mu)` that returns the positive pole of $\det G^{-1}=0$ for constant self-energies, and `hp_mu(S11, S12)`.

```python starter
import numpy as np

def spectrum(eps, S11, S12, mu):
    return eps + S11 - mu

def hp_mu(S11, S12):
    return S11
```

```python solution
import numpy as np

def spectrum(eps, S11, S12, mu):
    return np.sqrt((eps + S11 - mu) ** 2 - S12**2)

def hp_mu(S11, S12):
    return S11 - S12
```

```python tests
import numpy as np
gn = 0.3
mu = hp_mu(2 * gn, gn)
check_close(mu, gn, "first order: mu = g n")
check_close(spectrum(0.5, 2 * gn, gn, mu), np.sqrt(0.5 * (0.5 + 0.6)), "Bogoliubov's formula")
check_close(spectrum(0.0, 2 * gn, gn, mu), 0.0, "gapless")
check(spectrum(0.0, 2 * gn, gn, 0.9 * gn) > 0.05, "a wrong mu opens a false gap")
```

**Line by line.**

- $\Sigma_{11}=2gn_0$: Hartree plus Fock, equal for a contact force.
- $\det=0$: $\omega^2=(\epsilon+\Sigma_{11}-\mu)^2-\Sigma_{12}^2$. The minus sign (fermions: plus) is the statistics.
:::

## 30.3 Corrections

Even at $T=0$ not all particles are in the condensate:

$$\frac{n-n_0}n=\frac{8}{3\sqrt\pi}\sqrt{na^3},\qquad\frac EN=\frac{2\pi\hbar^2an}{m}\left[1+\frac{128}{15\sqrt\pi}\sqrt{na^3}+\dots\right].$$

The second is the **Lee–Huang–Yang** term, measured with cold atoms. In mixtures where mean-field terms nearly cancel it stabilises *quantum droplets*. In liquid helium-4 only about 7 % of atoms are condensed, and $na^3\approx0.2$ is no small parameter.

:::exercise Lee, Huang and Yang
In units $\hbar=m=1$, $gn=1$: the energy correction per volume is $\frac12\int\frac{\dd^3k}{(2\pi)^3}\left[E_k-\epsilon_k-1+\frac{1}{2\epsilon_k}\right]$, exactly $\frac{8}{15\pi^2}$. The depletion is $\int\frac{\dd^3k}{(2\pi)^3}\frac12\left[\frac{\epsilon_k+1}{E_k}-1\right]=\frac{1}{3\pi^2}$. Write `lhy()` that returns both numerically.

```python starter
import numpy as np

def lhy():
    return 0.0, 0.0
```

```python solution
import numpy as np

def lhy():
    u = (np.arange(200000) + 0.5) / 200000
    k = u / (1 - u); jac = 1 / (1 - u) ** 2 / 200000
    e = k * k / 2; E = np.sqrt(e * (e + 2))
    # for large k use E - e - 1 = -1/(E + e + 1) to avoid cancellation
    f = -1 / (E + e + 1) + 1 / (2 * e)
    d = 0.5 * (1 / (E * (E + e + 1)))
    m = k * k / (2 * np.pi**2) * jac
    return 0.5 * np.sum(m * f), np.sum(m * d)
```

```python tests
import numpy as np
a, b = lhy()
check_close(a, 8 / 15 / np.pi**2, "energy: 8/(15 pi^2)", tol=1e-4)
check_close(b, 1 / 3 / np.pi**2, "depletion: 1/(3 pi^2)", tol=1e-5)
```

**Line by line.**

- The term $\frac1{2\epsilon_k}$ is the second-order correction to the scattering length. It removes a divergence that comes from using a contact force.
- $E-\epsilon-1=\frac{E^2-(\epsilon+1)^2}{E+\epsilon+1}=\frac{-1}{E+\epsilon+1}$: algebra instead of subtracting large numbers.
:::

## 30.4 Lifetimes

Phonon spectra that bend *upwards* allow one phonon to decay into two (**Beliaev damping**, rate $\propto k^5$ in 3D). At finite $T$ a phonon can be absorbed by thermal ones (Landau damping). In helium the spectrum has a maximum and a **roton** minimum. Feynman connected it with the measured structure factor, $E_k=\frac{\hbar^2k^2}{2mS(k)}$.

## 30.5 Magnons

Spins of size $S$ map to bosons (Holstein and Primakoff): $S^z=S-a^\dagger a$, $S^+=\sqrt{2S-a^\dagger a}\;a$. Ferromagnet: $\omega_{\mathbf k}=2JS\sum(1-\cos)$, exact for one magnon. Antiferromagnet with $z$ neighbours, $\gamma_{\mathbf k}=\frac1z\sum\ee^{\ii\mathbf{k\delta}}$:

$$\omega_{\mathbf k}=JSz\sqrt{1-\gamma_{\mathbf k}^2},\qquad\langle S^z\rangle=S-\frac12\left\langle\frac{1}{\sqrt{1-\gamma^2}}-1\right\rangle .$$

Magnon interactions of order $1/S$ give a self-energy: on the square lattice in Hartree–Fock a uniform factor $1.158$ for $S=\frac12$ (Oguchi). Non-collinear magnets have three-magnon terms, and decays that make magnons broad. Magnons coupled to electrons in metals suffer Landau damping $\propto\omega/q$.

:::quiz single
Linear spin-wave theory finds $\langle S^z\rangle=0.303$ for the $S=\frac12$ square lattice, and quantum Monte Carlo 0.307. In one dimension the integral diverges. Meaning?
- [x] In two dimensions order survives at $T=0$; in one dimension quantum fluctuations destroy it
- [ ] The lattice melts
- [ ] In one dimension the moment is infinite
- [ ] Spin-wave theory is useless
> $\int\frac{\dd^dk}{k}$ diverges for $d=1$. The true 1D ground state has power-law correlations and spinons (module 24).
:::

:::quiz single
Spin-wave theory for a two-dimensional magnet without anisotropy at finite temperature gives an infinite number of magnons. The conclusion is
- [ ] the theory is wrong
- [x] long-range order is impossible at any finite temperature
- [ ] the magnet melts
- [ ] spins are classical
> This is the Mermin–Wagner theorem. Real 2D magnets order because of anisotropy.
:::

## 30.6 Bosons on a lattice

The **Bose–Hubbard** model $-t\sum b^\dagger_ib_j+\frac U2\sum n(n-1)$ goes from superfluid to a Mott insulator with exactly $n$ particles per site. Mean field with the exact atomic function: transition when $1=zt\left[\frac{n+1}{Un-\mu}+\frac{n}{\mu-U(n-1)}\right]$, i.e. $U_c\approx5.8\,zt$ for $n=1$. It's the bosonic Hubbard I, and here it works well in 3D. First seen with cold atoms in 2002.

:::quiz multi
Which statements hold for a weakly interacting Bose gas?
- [x] The interaction energy per particle is $\frac{gn}{2}$ in a condensate and $gn$ for thermal bosons
- [x] Particle and hole parts mix with $u_k^2-v_k^2=1$
- [ ] $\Sigma_{12}$ vanishes
- [x] A drag force appears only above a critical velocity
> The factor 2 between condensate and thermal gas is the exchange term: identical bosons in different states bunch.
:::

## 30.7 Superfluid helium: two fluids, three sounds, vortices

Liquid ⁴He is dense and strongly interacting: only about 7 % of the atoms sit in the condensate, yet *all* of it is superfluid at $T=0$. The condensate fraction and the superfluid density are different things. The second is defined by the response to a *transverse* probe, a slowly turning vessel:

$$\rho_n=\lim_{q\to0}\chi^T(q,0),\qquad\rho_s=\rho-\rho_n,\qquad\chi^L(q\to0)=\rho\ \text{(always)}.$$

A normal liquid has $\chi^T=\chi^L$. In a superfluid they differ, and the phase of the condensate gives $\mathbf v_s=\frac\hbar m\nabla\varphi$.

**Excitations.** Phonons at small $k$, then a minimum, the **roton**, at $k_0=1.9$ Å⁻¹ with $\Delta=8.6$ K. Feynman: $E(k)\le\frac{\hbar^2k^2}{2mS(k)}$, so the minimum is the shadow of the peak in the structure factor. Landau's critical velocity is set by rotons, 58 m/s, in practice much less because of vortices. In the language of this course: $\Sigma_{11},\Sigma_{12}$ are large, but the identities of 30.2 still guarantee sound. The one-particle and density spectra share their poles, because the condensate mixes them.

**Two fluids.** At $T>0$ the gas of excitations is the normal part, $\rho_n=\frac{1}{3}\int\frac{\dd^3p}{(2\pi\hbar)^3}p^2\left(-\frac{\partial n}{\partial E}\right)$. It carries all entropy. So there are two sounds:

| Sound | What moves | Speed |
|---|---|---|
| First | both parts together: density | 238 m/s |
| Second | against each other: *temperature* waves | $c_2^2=\frac{\rho_s}{\rho_n}\frac{Ts^2}{c_v}\to\frac{c_1^2}3$ for $T\to0$ |
| Quasi-particle (collisionless) | the excitations themselves | near $c_1$ |

**Vortices.** The phase must return to itself: $\oint\mathbf v_s\cdot\dd\mathbf l=n\frac hm$. A rotating superfluid is pierced by lines, each with one quantum, $n_v=\frac{2m\Omega}{h}$. Their structure comes from the **non-uniform** condensate, $\left[-\frac{\hbar^2\nabla^2}{2m}-\mu+g|\Phi|^2\right]\Phi=0$ (Gross and Pitaevskii), with a core of the size of the healing length.

:::quiz single
A bucket of superfluid helium at $T\approx0$ is slowly set into rotation. What does the liquid do?
- [ ] It turns with the bucket
- [x] It stays at rest until the bucket is fast enough for the first vortex
- [ ] It turns the other way
- [ ] It becomes normal
> The transverse response vanishes at $T=0$: walls can't drag the superfluid part.
:::

## This module on one page

- $b_0\to\sqrt{N_0}$. $E=\sqrt{\epsilon(\epsilon+2gn)}$, sound $c=\sqrt{gn/m}$.
- $\Sigma_{11}=2gn_0$, $\Sigma_{12}=gn_0$; $\mu=\Sigma_{11}(0)-\Sigma_{12}(0)$ exactly.
- Depletion $\frac{8}{3\sqrt\pi}\sqrt{na^3}$, LHY energy.
- Magnons: bosons with $1/S$ interactions.
- Bose–Hubbard: superfluid–Mott transition.

| Common mistake | Better |
|---|---|
| Self-consistent HFB with its gap | Popov approximation or keep Hugenholtz–Pines |
| Contact force without renormalisation | Use $a$, subtract $\frac1{2\epsilon}$ |

## Challenge questions

**1.** Why do bosons with attractive contact interaction collapse?

:::answer
$gn<0$: $E_k^2=\epsilon_k(\epsilon_k-2|g|n)$ is negative for small $k$: exponentially growing density waves. In a trap with few atoms the smallest $k$ is finite and the gas is metastable.
:::

**2.** The specific heat of a superfluid at low $T$ is $\propto T^3$ and of an ideal Bose gas $\propto T^{3/2}$. Why?

:::answer
Density of states: sound with $E\propto k$ has $\rho(E)\propto E^2$, so $C\propto T^3$ (Debye). Free particles, $E\propto k^2$: $\rho\propto\sqrt E$, $C\propto T^{3/2}$. The interaction removes low-lying states.
:::

## Plan your project: Bogoliubov on a ring

Bose–Hubbard ring with 6 sites and 6 particles. Compute ground-state energy, occupation of $k=0$ and the lowest excitation at $k=\frac{2\pi}6$ exactly, and compare with Bogoliubov's theory (number-conserving version, $n=1$) for $U/t=0.1$ to 5.

**Plan before you code.** Basis: all ways to put 6 bosons on 6 sites (462). $\epsilon_k=2t(1-\cos k)$. Bogoliubov energy: $\frac{UN(N-1)}{2L}-2tN+\frac12\sum_{k\ne0}(E_k-\epsilon_k-Un)$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations_with_replacement

L, N = 6, 6
basis = sorted({tuple(np.bincount(c, minlength=L)) for c in combinations_with_replacement(range(L), N)})
index = {s: i for i, s in enumerate(basis)}
D = len(basis)

def hop(a, b):                                                   # matrix of b_a^+ b_b
    M = np.zeros((D, D))
    for j, s in enumerate(basis):
        if s[b]:
            q = list(s); f = np.sqrt(q[b]); q[b] -= 1; f *= np.sqrt(q[a] + 1); q[a] += 1
            M[index[tuple(q)], j] = f
    return M

K = -sum(hop(i, (i + 1) % L) + hop((i + 1) % L, i) for i in range(L))
V = np.diag([sum(n * (n - 1) / 2 for n in s) for s in basis]).astype(float)
n0 = sum(hop(i, j) for i in range(L) for j in range(L)) / L       # occupation of k = 0
shift = np.zeros((D, D))
for j, s in enumerate(basis): shift[index[s[-1:] + s[:-1]], j] = 1

k = 2 * np.pi * np.arange(1, L) / L
eps = 2 * (1 - np.cos(k))
print("states:", D)
print(" U/t    E exact    E Bogoliubov    N0/N exact  Bogoliubov    gap(k=pi/3) exact  Bogoliubov   free")
for U in (0.1, 0.5, 1.0, 2.0, 5.0):
    e, v = np.linalg.eigh(K + U * V + 1e-7 * (shift + shift.T))    # tiny term: sorts states by momentum
    g = v[:, 0]
    mom = np.einsum("ia,ij,ja->a", v, shift, v)                    # cos of the momentum
    i = next(a for a in range(1, D) if abs(mom[a] - np.cos(np.pi / 3)) < 1e-3)
    E = np.sqrt(eps * (eps + 2 * U * N / L))
    e_b = U * N * (N - 1) / 2 / L - 2 * N + 0.5 * np.sum(E - eps - U * N / L)
    dep = np.sum(0.5 * ((eps + U * N / L) / E - 1))
    print(f"{U:4.1f}  {e[0]:9.4f}   {e_b:9.4f}         {g @ n0 @ g / N:.4f}      {1-dep/N:.4f}            {e[i]-e[0]:7.4f}       {E[0]:7.4f}    {eps[0]:6.3f}")
```

The program prints:

```text
states: 462
 U/t    E exact    E Bogoliubov    N0/N exact  Bogoliubov    gap(k=pi/3) exact  Bogoliubov   free
 0.1   -11.7557    -11.7568         0.9993      0.9992             1.0800        1.0954     1.000
 0.5   -10.8661    -10.8856         0.9889      0.9876             1.3500        1.4142     1.000
 1.0    -9.8888     -9.9455         0.9693      0.9670             1.6166        1.7321     1.000
 2.0    -8.2238     -8.3529         0.9226      0.9228             2.0269        2.2361     1.000
 5.0    -4.7565     -4.6967         0.7198      0.8014             3.1472        3.3166     1.000
```

**Line by line.**

- `hop` includes the bosonic factors $\sqrt{n}$ and $\sqrt{n+1}$.
- `shift` moves the whole ring by one site. A tiny admixture lets the diagonalisation return states with definite $\cos$ of the momentum, so the density wave can be picked.
- For small $U$ the energies agree to three or four digits, although there are only 6 particles.
- The first excitation is far above the free value: collective hardening, $E=\sqrt{\epsilon(\epsilon+2Un)}$.
- At $U=5t$ theory clearly overestimates the condensate: the system approaches the Mott state, which no expansion around a condensate contains.
:::

**Going further.** Use 12 particles on 6 sites ($n=2$) and check that Bogoliubov's theory gets better with density at fixed $U/t$, as $\gamma=U/nt$ says.

## The research frontier

Quantum droplets and supersolids of dipolar atoms rest on the Lee–Huang–Yang term. Magnon decay and topological magnons in van der Waals magnets need non-linear spin-wave self-energies.

**Read next.** Module 31: changing scale.

## Sixteen books, one chapter

:::merge
all: A condensate gives normal and anomalous self-energies and a gapless sound mode.
agd 5:30.1,30.2,30.3,30.4 | develops the diagram technique for condensates and the decay of excitations.
fetter 6:30.1,30.2,30.3; 10:30.1; 14:30.4 | derives Hugenholtz–Pines, Bogoliubov and the physics of helium.
mahan 11:30.1,30.4; 1:30.5 | discusses helium-4 and spin waves.
altland 5:30.1; 1:30.5 | derives superfluidity from a field integral.
coleman 11:30.1; 4:30.5 | explains broken phase symmetry and magnon models.
bruus 1:30.1 | gives second quantisation for bosons as a basis.
mattuck 7:30.1; 13:30.4 | introduces bosons and collective excitations.
stefanucci 16:30.2 | provides a general theory of boson propagators on the contour.
martin 25:30.4 | shows path-integral Monte Carlo of helium.
pines 6:30.7; 7:30.2,30.7; 8:30.7; 9:30.7; 10:30.7; 11:30.7; 12:30.7; 13:30.7; 14:30.2,30.3; 15:30.7 | devotes its second volume to superfluids. Section 30.7 follows it.
wen 3:30.1,30.2,30.6 | treats interacting bosons with path integrals and effective theories.
differ: Sign of the anomalous function and of the second row; n or n0 in gn. Differences are of higher order.
:::

**Further reading on this topic**

:::books
fetter | Chapters 6 and 14 | Bose systems in depth
agd | Chapter 5 | Diagrams with a condensate
:::
