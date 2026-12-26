---
title: "Hartree–Fock: the First Self-Energy of Interaction"
part: Part II · Self-Energies, One by One
focus: ★★★ Core
time: 7 h
summary: The static mean field of the other electrons. Hartree and Fock diagrams evaluated; self-interaction; the exchange self-energy of the electron gas and its strange velocity; energies in powers of the density; Hartree–Fock for the Hubbard model; broken symmetry, magnetism and antiferromagnetic gaps; self-consistency as a sum of diagrams; and what static means. Project - unrestricted Hartree–Fock for the dimer and the square lattice.
tag: Scenario 3. Each electron feels the average of all others, and changes places with those of equal spin.
first: 1,2,4,5
---

Now electrons interact with each other. First order in the interaction gives two diagrams without any frequency dependence. They shift levels, change band widths and can break symmetries, but give no lifetime.

:::start
plain: In a crowded train you adjust to the average position of the others. That's Hartree. You also keep some extra distance to people who are just like you. That's Fock, and it comes from Pauli's principle, not from any force.
can: calculate exchange energies in the electron gas
can: solve mean-field equations for magnetism
can: say what is missing without correlation
words: Hartree term, Fock exchange, self-interaction, mean field, Stoner criterion, antiferromagnet, broken symmetry, band gap
:::

## 9.1 Two diagrams

| | |
|---|---|
| **Scenario** | two-body interaction $V$, first order, self-consistent density |
| **Diagrams** | closed loop (Hartree), arc (Fock) |
| **Self-energy** | $\Sigma^H(\mathbf r)=\int V(\mathbf r-\mathbf r')n(\mathbf r')\dd^3r'$, $\ \Sigma^F_\sigma(\mathbf r,\mathbf r')=-V(\mathbf r-\mathbf r')\langle c^\dagger_{\mathbf r'\sigma}c_{\mathbf r\sigma}\rangle$ |
| **Valid** | weak coupling; high density in the electron gas; starting point for the rest |
| **Lacks** | lifetimes, satellites, screening, dynamic correlation |

:::feyn Hartree and Fock
g 0 2 1.2 2
g 1.2 2 2.4 2
w 1.2 2 1.2 1
g 1.2 1 1.2 1 0.45
g 4.4 2 5.4 2
g 5.4 2 7.4 2
g 7.4 2 8.4 2
w 5.4 2 7.4 2 0.55
:::

The **self-interaction** of an electron with its own density cancels between the two. Hartree alone would let a single electron repel itself.

:::quiz single
Hartree theory for a hydrogen atom gives a wrong energy because
- [ ] relativity is neglected
- [ ] the nucleus moves
- [ ] exchange is missing between protons
- [x] the electron repels itself
> With one electron, exchange must cancel the Hartree term exactly. Hartree alone leaves the self-interaction.
:::

## 9.2 Exchange in the electron gas

The Hartree term cancels against the positive background. Exchange doesn't:

$$\Sigma^F(k)=-\int_{k'<k_F}\frac{\dd^3k'}{(2\pi)^3}\frac{4\pi e^2}{|\mathbf k-\mathbf k'|^2}=-\frac{e^2k_F}{\pi}\left[1+\frac{1-x^2}{2x}\ln\left|\frac{1+x}{1-x}\right|\right],\quad x=\frac k{k_F}.$$

Large and negative: $-\frac{2e^2k_F}{\pi}$ at the bottom of the band and half of that at $k_F$. For $r_s=4$ that is $-8.3$ eV and $-4.2$ eV, compared with a Fermi energy of 3.1 eV. So the occupied band becomes much *wider*, more than twice as wide as in experiment. And the slope is infinite at $k_F$, so the density of states would vanish there. Both errors come from the bare long-range force, and **screening** removes them (module 11 and 12).

:::widget exchange
:::

:::exercise Exchange energy per electron
Average $\frac12\Sigma^F(k)$ over the Fermi sphere. With $e^2/2a_0=1$ Ry and $k_Fa_0=1.9192/r_s$, write `exchange_energy(rs)` in Ry per electron by numerical integration.

```python starter
import numpy as np

def exchange_energy(rs):
    kF = 1.9192 / rs
    return -2 * kF / np.pi
```

```python solution
import numpy as np

def exchange_energy(rs):
    kF = 1.9192 / rs
    n = 4000
    x = (np.arange(n) + 0.5) / n
    F = 1 + (1 - x**2) / (2 * x) * np.log((1 + x) / (1 - x))
    sigma = -2 * kF / np.pi * F                        # in Ry, since e^2 = 2 Ry * a0
    return 0.5 * np.mean(3 * x**2 * sigma)
```

```python tests
check_close(exchange_energy(1.0), -0.9163, "the famous -0.916 / r_s", tol=1e-3)
check_close(exchange_energy(4.0), -0.9163 / 4, "scales as 1/r_s", tol=1e-3)
```

**Line by line.**

- $3x^2\dd x$ is the share of electrons between $x$ and $x+\dd x$.
- The factor ½ avoids counting each pair twice. An energy is *not* the sum of the self-energies.
- With the kinetic energy, $E/N=\frac{2.21}{r_s^2}-\frac{0.916}{r_s}$ Ry. The minimum at $r_s=4.8$ explains why metals hold together.
:::

## 9.3 The Hubbard model

The interaction acts only between opposite spins, so there is no Fock term (with spin conserved), and

$$\Sigma_{i\sigma}=U\langle n_{i\bar\sigma}\rangle .$$

In a uniform state a constant. All interest is in *non-uniform or spin-polarised* solutions.

**Ferromagnet.** If $n_\up\ne n_\dn$, bands shift by $\pm Um/2$. It pays when the gain in interaction energy exceeds the kinetic cost: $U\rho(E_F)>1$ (**Stoner**; $\rho$ per spin).

**Antiferromagnet.** With $\langle n_{i\up}-n_{i\dn}\rangle=\pm m$ on the two sublattices, up and down electrons feel a potential $\mp\frac{Um}2$ that alternates:

$$E_k=\pm\sqrt{\epsilon_k^2+\Delta^2},\qquad\Delta=\frac{Um}2,\qquad\frac1U=\frac1N\sum_{k\in\text{all}}\frac{1}{2\sqrt{\epsilon_k^2+\Delta^2}}\tanh\frac{\beta E_k}{2}.$$

At half filling with perfect nesting, $\epsilon_{\mathbf k+\mathbf Q}=-\epsilon_{\mathbf k}$, any $U>0$ opens a gap. Seen from the original band this gap *is* a self-energy with a pole, $\Sigma(\mathbf k,\omega)=\frac{\Delta^2}{\omega+\epsilon_{\mathbf k}}$: eliminate the partner state at $\mathbf k+\mathbf Q$ as in module 2.

:::exercise The antiferromagnetic gap
Write `af_gap(U, eps)` for given band energies `eps` (all $k$, $T=0$) that solves $1=\frac UN\sum\frac1{2E_k}$ by bisection.

```python starter
import numpy as np

def af_gap(U, eps):
    return U / 2
```

```python solution
import numpy as np

def af_gap(U, eps):
    f = lambda D: U * np.mean(0.5 / np.sqrt(eps**2 + D**2)) - 1     # falls with D
    lo, hi = 1e-10, U / 2
    if f(lo) < 0:
        return 0.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo
```

```python tests
import numpy as np
check_close(af_gap(4.0, np.array([-1.0, 1.0])), np.sqrt(4.0 - 1), "dimer: Delta = sqrt(U^2/4 - t^2)", tol=1e-8)
check(af_gap(1.5, np.array([-1.0, 1.0])) == 0, "dimer below U = 2t: no moment")
k = 2 * np.pi * (np.arange(200) + 0.5) / 200
e = -2 * (np.cos(k)[:, None] + np.cos(k)).ravel()
check_close(af_gap(40.0, e), 20 - 4 / 40, "strong coupling: full moment, small correction", tol=2e-2)
check(af_gap(2.0, e) > 0.1, "square lattice: gap at U = 2t")
```

**Line by line.**

- $f(0^+)$ tells whether there is a solution: on the square lattice it diverges logarithmically (squared, due to the van Hove peak), so there is always one.
- For the dimer $\epsilon=\pm t$ and the condition $\sqrt{t^2+\Delta^2}=U/2$ is solved at sight.
:::

:::quiz single
Mean-field theory opens a gap in the half-filled square lattice for any $U>0$. What makes this lattice special?
- [ ] Its size
- [x] Half of all states at the Fermi surface are mapped on the other half by $\mathbf Q=(\pi,\pi)$
- [ ] It has no Fermi surface
- [ ] Its spins are classical
> Nesting makes the susceptibility at $\mathbf Q$ diverge at low temperature.
:::

## 9.4 Symmetry breaking: gain and price

For the dimer, mean-field theory finds magnetism above $U=2t$ with the energy $-2t^2/U$. The exact ground state is a singlet with energy $-4t^2/U$ and no moment at any time. What did mean field do? It found one of the two configurations $\up\dn$, $\dn\up$ between which the true state resonates. In large lattices the switching takes forever and the order is real. In small ones it isn't. The mean-field *gap* is nevertheless reasonable, because locally the moment exists.

:::quiz single
Restricted Hartree–Fock for the H₂ molecule at large distance gives an energy much too high. Why?
- [ ] The kinetic energy is wrong
- [x] Both electrons share one symmetric orbital, so half of the time both are on the same atom
- [ ] Exchange has the wrong sign
- [ ] The nuclei move
> $E\to U/2$ instead of 0. Unrestricted Hartree–Fock repairs the energy by breaking spin symmetry. The right cure is correlation: a self-energy with a pole (module 23).
:::

## 9.5 Self-consistency is a sum of diagrams

With the *self-consistent* density all diagrams are included in which first-order pieces are inserted into first-order pieces, to all orders. The variational principle says the same in other words: the best single Slater determinant minimises $\langle H\rangle$, and its orbital energies obey **Koopmans' theorem**: they are removal energies if nothing relaxes.

In practice one iterates $h\to\rho\to\Sigma\to h$ with mixing. Beware of several solutions. The one you find depends on the start.

:::quiz multi
Hartree–Fock is static: $\Sigma$ doesn't depend on $\omega$. What follows?
- [x] No lifetime
- [x] $Z=1$
- [x] No satellites
- [ ] The occupation $n_{\mathbf k}$ is smeared even at $T=0$
> Each peak has full weight, since only the frequency dependence of $\Sigma$ takes weight away. All these missing effects start in second order.
:::

## This module on one page

- $\Sigma^H=Vn$, $\Sigma^F=-V\rho$: static.
- Electron gas: $E/N=2.21/r_s^2-0.916/r_s$ Ry. Exchange makes the band too wide.
- Hubbard: $\Sigma_\sigma=Un_{\bar\sigma}$. Stoner: $U\rho>1$. Nesting: gap for any $U$.
- $\Sigma=\Delta^2/(\omega+\epsilon_k)$ for the antiferromagnet.
- No dynamics: $Z=1$, no lifetime.

| Common mistake | Better |
|---|---|
| Summing self-energies to get the total energy | Take ½ for the interaction part |
| Trusting mean-field $T_N$ | It's a scale for local moments, not for order |

## Challenge questions

**1.** Why does Hartree–Fock become exact for $r_s\to0$ although the Coulomb force is long-ranged?

:::answer
Kinetic energy grows as $1/r_s^2$, the interaction as $1/r_s$. The ratio vanishes. The next term, though, isn't of order $r_s^0$ but contains $\ln r_s$: second order diverges because of the small-$q$ part of $V(q)=4\pi e^2/q^2$, and one must sum the bubbles first (Gell-Mann and Brueckner 1957: $0.0622\ln r_s-0.093$ Ry).
:::

**2.** A periodic potential opens a gap at the zone boundary. Compare with the antiferromagnet.

:::answer
Mathematically the same: two degenerate states coupled by a matrix element. But here the potential is made by the electrons themselves, has opposite sign for the two spins, and disappears above $T_N$. The total charge is uniform. That is why band theory without spin polarisation makes these systems metallic.
:::

## Plan your project: unrestricted Hartree–Fock

(a) Solve the dimer self-consistently from a random start and compare energy, gap, double occupancy and local moment with the exact values. (b) Compute gap and staggered moment of the half-filled square lattice for several $U$, and the mean-field $T_N$. Compare the moments with known quantum Monte Carlo values.

**Plan before you code.** (a) Two $2\times2$ Hamiltonians with diagonal $U\langle n_{\bar\sigma}\rangle$. (b) Gap equation above.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

def uhf(U, seed=0):
    n = np.random.default_rng(seed).uniform(0.2, 0.8, (2, 2))     # n[spin, site]
    n /= n.sum(1, keepdims=True)
    for _ in range(3000):
        new, E = np.zeros((2, 2)), 0
        lv = []
        for s in (0, 1):
            e, v = np.linalg.eigh(np.array([[0, -1.0], [-1.0, 0]]) + U * np.diag(n[1 - s]))
            new[s] = v[:, 0] ** 2; E += e[0]; lv += [e[0], e[1]]
        E -= U * np.sum(new[0] * new[1])
        if abs(new - n).max() < 1e-12: break
        n = 0.6 * n + 0.4 * new
    return E, abs(n[0, 0] - n[1, 0]), np.sum(n[0] * n[1]) / 2, min(lv[1], lv[3]) - max(lv[0], lv[2])

print("Hubbard dimer, t = 1")
print("  U    E(HF)    E(exact)   moment   docc(HF)  docc(exact)   gap(HF)  gap(exact)")
for U in (1.0, 2.0, 3.0, 6.0, 12.0):
    E, m, d, g = uhf(U)
    r = np.sqrt(U * U + 16)
    print(f"{U:4.0f}  {E:7.4f}  {(U-r)/2:8.4f}   {m:7.4f}   {d:7.4f}   {(1-U/r)/4:7.4f}      {g:7.4f}   {r-2:7.4f}")

k = 2 * np.pi * (np.arange(400) + 0.5) / 400
e = -2 * (np.cos(k)[:, None] + np.cos(k)).ravel()
a = np.maximum(abs(e), 1e-9)                              # avoids 0/0 on the Fermi surface
def solve(f, lo, hi):
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return lo
print("\nsquare lattice, half filling, mean field")
print("  U    gap Delta   staggered moment m = 2 Delta/U    T_N")
for U in (2.0, 4.0, 8.0):
    D = solve(lambda x: U * np.mean(0.5 / np.sqrt(e**2 + x * x)) - 1, 1e-9, U / 2)
    T = solve(lambda T: U * np.mean(0.5 * np.tanh(a / 2 / T) / a) - 1, 1e-3, U)
    print(f"{U:4.0f}   {D:7.4f}      {2*D/U:7.4f}                      {T:7.4f}")
print("limit of large U: classical moment 1, quantum Heisenberg moment 0.614; true T_N in two dimensions: 0")
```

The program prints:

```text
Hubbard dimer, t = 1
  U    E(HF)    E(exact)   moment   docc(HF)  docc(exact)   gap(HF)  gap(exact)
   1  -1.5000   -1.5616    0.0000    0.2500    0.1894       2.0000    2.1231
   2  -1.0000   -1.2361    0.0277    0.2498    0.1382       2.0008    2.4721
   3  -0.6667   -1.0000    0.7454    0.1111    0.1000       3.0000    3.0000
   6  -0.3333   -0.6056    0.9428    0.0278    0.0420       6.0000    5.2111
  12  -0.1667   -0.3246    0.9860    0.0069    0.0128      12.0000   10.6491

square lattice, half filling, mean field
  U    gap Delta   staggered moment m = 2 Delta/U    T_N
   2    0.3761       0.3761                       0.2056
   4    1.3813       0.6907                       0.7398
   8    3.5710       0.8927                       1.8431
limit of large U: classical moment 1, quantum Heisenberg moment 0.614; true T_N in two dimensions: 0
```

**Line by line.**

- Subtracting $U\sum n_\up n_\dn$ corrects the double counting in the sum of level energies.
- Below $U=2$ the start has no influence and the moment dies. Above it, a moment forms, on site 1 or 2 depending on the start.
- For large $U$ the mean-field energy goes to half of the exact one: the resonance between the two spin patterns is missing.
- The exact gap of the dimer is $\sqrt{U^2+16t^2}-2t$. Hartree–Fock finds the gap of the right size, some 15 % too large at the larger $U$.
- On the lattice, the mean-field moment is too large, since quantum fluctuations reduce it to 0.61 at strong coupling. The mean-field $T_N$ grows with $U$ and has nothing to do with the true one: in two dimensions there is no order at finite $T$ (Mermin and Wagner), and at large $U$ in three dimensions $T_N\sim t^2/U$ *falls*.
:::

**Going further.** Dope the square lattice in a supercell and find stripes.

## The research frontier

Hybrid functionals mix a part of Fock exchange into density-functional theory. Moiré materials have such flat bands that Hartree–Fock predicts a zoo of broken symmetries, and much current research asks which of them survive correlation.

**Read next.** Module 10: the first dynamic self-energy.

## Sixteen books, one chapter

:::merge
all: First order gives a static field, direct and exchange, usually solved self-consistently.
mattuck 4:9.1; 11:9.5 | sums bubbles and open oysters, his names for Hartree and Fock.
fetter 4:9.1,9.5; 8:9.2; 15:9.1,9.5 | derives it from diagrams and applies it to atomic nuclei as well.
mahan 1:9.3; 5:9.2 | evaluates everything for the electron gas.
agd 4:9.2 | uses it as input for the Fermi liquid.
bruus 2:9.2; 4:9.3,9.4; 14:9.2 | separates mean-field theory from diagrams, with magnetism as an example.
coleman 7:9.1,9.2; 13:9.3 | derives Stoner theory with a path integral.
altland 5:9.3; 6:9.4 | sees mean fields as saddle points.
stefanucci 8:9.1,9.2,9.5 | has a complete chapter, including two-electron ground states.
martin 4:9.4,9.5; 6:9.4 | compares Hartree–Fock with density-functional theory and with wave functions.
economou 13:9.3 | shows a Hubbard example.
negele 4:9.4 | treats broken symmetry in general.
kadanoff 3:9.1 | derives both diagrams from the equation of motion.
fradkin 3:9.4 | finds magnetic states with fields.
wen 5:9.4 | adds density waves of interacting fermions.
differ: Sizes of energies: Ry (Mahan, Fetter) or Hartree (Stefanucci, Martin), a factor of two.
:::

**Further reading on this topic**

:::books
stefanucci | Chapter 8 | Hartree–Fock from Green's functions
bruus | Chapter 4 | Mean-field theories of all kinds
:::
