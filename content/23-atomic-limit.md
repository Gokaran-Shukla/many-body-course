---
title: "From the Atom Outwards: Hubbard I, Slave Particles, Large N"
part: Part IV · Strong Correlation
focus: ★★ Important
time: 7 h
summary: Analytic approaches that start from strong coupling. Equation-of-motion decoupling and Hubbard's first approximation; Hubbard III as an alloy; Gutzwiller's wave function and the Brinkman–Rice transition; slave bosons and rotationally invariant versions; large-N theory of the Kondo lattice and heavy bands; the t–J model; and a comparison. Project - four theories of the Mott transition compared.
tag: Scenario 14. Start with isolated atoms, or with constrained electrons, and let them move.
first: 1,2,3,5
---

If $U$ is the largest energy, it's natural to solve the atom exactly and treat hopping as small. Or to say: double occupation is so expensive that electrons must be *constrained*. These ideas give simple formulas, each correct in one corner. Together they frame the full solution of module 21.

:::start
plain: On a chessboard where two pieces may not share a square, movement depends on empty squares. You can describe it with rules for each piece, or by an average: how likely is it that the next square is free? The second way gives slow, heavy pieces.
can: derive Hubbard's bands
can: compute Gutzwiller's Z
can: use slave bosons and large N for heavy fermions
words: Hubbard band, Hubbard I approximation, Gutzwiller approximation, Brinkman–Rice transition, slave boson, large-N expansion, heavy fermion, t–J model
:::

## 23.1 Hubbard I

Take the self-energy of the *atom* and use it in the lattice:

| | |
|---|---|
| **Self-energy** | $\Sigma_\sigma(\omega)=Un_{\bar\sigma}+\dfrac{U^2n_{\bar\sigma}(1-n_{\bar\sigma})}{\omega+\mu-U(1-n_{\bar\sigma})}$ |
| **Valid** | $T\gg W$ or localised shells; atomic limit exact; first two moments exact |
| **Fails** | Luttinger's theorem, small $U$ (a gap for any $U$), no broadening |

The same result comes from the equation of motion (module 3) if one cuts the chain by $\langle\langle n_{i\bar\sigma}c_{j\sigma};c^\dagger\rangle\rangle\approx n_{\bar\sigma}\langle\langle c_{j\sigma};c^\dagger\rangle\rangle$ for the hopping terms. Two poles for each $\mathbf k$: **lower and upper Hubbard band**, with weights $1-n_{\bar\sigma}$ and $n_{\bar\sigma}$ for $U\gg W$. A band that holds *one* electron per site instead of two: this has no analogue in band theory. At half filling

$$\Sigma=\frac{U^2}{4\omega},\qquad E_{\mathbf k}=\frac{\epsilon_{\mathbf k}\pm\sqrt{\epsilon_{\mathbf k}^2+U^2}}2 .$$

:::widget hubbardI
:::

**Hubbard III** lets the other spin species act as frozen random potential $0$ or $U$: exactly the CPA of module 8. It broadens the bands, and has a gap only above $U_c=D$ on the Bethe lattice with half width $D$. But it has no quasiparticles, since a frozen potential always scatters.

:::quiz single
The lower Hubbard band of a half-filled system holds how many electrons per site?
- [ ] Two
- [x] One
- [ ] Half
- [ ] It depends on $t$
> Its weight is $1-n_{\bar\sigma}=\frac12$ per spin. That's why it's full with one electron per site, unlike an ordinary band.
:::

## 23.2 Gutzwiller

Start from the Fermi sea and *reduce* double occupancy: $\ket{\Psi}=\prod_i(1-\eta\,n_{i\up}n_{i\dn})\ket{FS}$. Gutzwiller's approximation evaluates it by counting: hopping is reduced by a factor $q(d)$ that depends on the double occupancy $d$. At half filling $q=8d(1-2d)$ and

$$E(d)=q(d)\,\bar\epsilon+Ud\quad\Rightarrow\quad d=\frac14\left(1-\frac U{U_c}\right),\quad Z=q=1-\left(\frac U{U_c}\right)^2,\quad U_c=8|\bar\epsilon| .$$

($\bar\epsilon$ is the kinetic energy per site of free electrons.) At $U_c$ the mass diverges: **Brinkman–Rice** transition. A good account of the *metallic* side: it's the low-energy part of DMFT without Hubbard bands. The insulator ($d=0$) is too simple.

:::exercise Gutzwiller at any filling
For density $n$ (paramagnet) $q=\frac{\left[\sqrt{(1-n+d)(\frac n2-d)\,}\;+\sqrt{d\,(\frac n2-d)}\right]^2}{\frac n2(1-\frac n2)}$. Write `gutzwiller(U, n, e0)` that minimises $q\,e_0+Ud$ on a fine grid of $d$ and returns `(d, q)`.

```python starter
import numpy as np

def gutzwiller(U, n, e0):
    d = n * n / 4
    return d, 1.0
```

```python solution
import numpy as np

def gutzwiller(U, n, e0):
    m = n / 2
    d = np.linspace(max(0, n - 1), m * m, 200001)
    q = (np.sqrt((1 - n + d) * (m - d)) + np.sqrt(d * (m - d))) ** 2 / (m * (1 - m))
    i = np.argmin(q * e0 + U * d)
    return d[i], q[i]
```

```python tests
e0 = -0.4244                                           # Bethe lattice, D = 1, both spins
Uc = 8 * 0.4244
d, q = gutzwiller(0.5 * Uc, 1.0, e0)
check_close((d, q), (0.125, 0.75), "half filling, U = Uc/2", tol=1e-3)
check(gutzwiller(1.2 * Uc, 1.0, e0)[1] < 1e-4, "beyond Uc: localised")
check_close(gutzwiller(1e4, 0.9, e0)[1], 2 * 0.1 / 1.1, "U = infinity: q = 2x/(1+x), doping x", tol=1e-2)
```

**Line by line.**

- The two roots describe a move of an electron into an empty or a singly occupied site.
- For $U=\infty$ mass diverges as $1/x$ towards half filling: every electron waits for a hole.
:::

## 23.3 Slave bosons

An exact rewriting: introduce bosons that mark whether a site is empty ($e$), singly ($p_\sigma$) or doubly ($d$) occupied, plus a fermion $f_\sigma$, with constraints on each site. Then $c_\sigma=z_\sigma f_\sigma$. In mean field (bosons as numbers) Kotliar and Ruckenstein's version reproduces Gutzwiller, with

$$\Sigma(\omega)=\left(1-\frac1Z\right)\omega+\text{const}.$$

A self-energy *linear in ω* for all frequencies: quasiparticles only. Fluctuations of the bosons bring back the Hubbard bands. **Rotationally invariant** slave bosons (RISB) use a full matrix of amplitudes and treat Hund's coupling and crystal fields of $d$ and $f$ shells, with $\Sigma(\omega)=\omega(1-[RR^\dagger]^{-1})+[R]^{-1}\lambda[R^\dagger]^{-1}$ (matrices). They are an inexpensive substitute for DMFT in many-orbital materials.

:::quiz single
Which property of the exact solution does a slave-boson mean field at half filling reproduce?
- [ ] The imaginary part of Σ
- [ ] The Hubbard bands at $\pm U/2$
- [x] $Z\to0$ at a finite critical $U$, with a Fermi surface that obeys Luttinger's theorem
- [ ] The entropy $\ln2$ of the insulator
> The static mean field contains only renormalised bands. The volume stays correct, since the $f$ fermions fill a band of the same shape.
:::

## 23.4 Large N and heavy fermions

Give the local moment $N$ spin components instead of 2. For $N\to\infty$ mean-field theory becomes *exact*. For the Kondo lattice with $H=\sum\epsilon c^\dagger c+\frac JN\sum c^\dagger ff^\dagger c$ write the spin as fermions $f$ with one per site, and decouple with $V\propto\langle f^\dagger c\rangle$: two hybridised bands

$$E_{\mathbf k}^\pm=\frac{\epsilon_{\mathbf k}+\lambda}{2}\pm\sqrt{\frac{(\epsilon_{\mathbf k}-\lambda)^2}4+V^2},\qquad\Sigma_c(\omega)=\frac{V^2}{\omega-\lambda}.$$

Below $T_K=D\,\ee^{-1/\rho J}$ immobile spins become part of the Fermi sea: the Fermi surface *includes* them, and the mass is $\frac{m^*}{m}\sim1+\frac{V^2}{\lambda^2}\sim\frac{D}{T_K}$, up to 1000. With exactly two electrons per cell: a **Kondo insulator**, such as SmB₆.

:::exercise The large-N Kondo scale
Mean-field equation at the transition ($V\to0$, $\lambda=0$, half filling): $\frac{1}{J}=\int_{-D}^{D}\rho\,\frac{\tanh(\epsilon/2T)}{2\epsilon}\dd\epsilon$ with constant $\rho=\frac1{2D}$. Write `tk(J, D)` by bisection in $\ln T$.

```python starter
import numpy as np

def tk(J, D=1.0):
    return D * np.exp(-1 / (J / 2 / D))
```

```python solution
import numpy as np

def tk(J, D=1.0):
    u = np.linspace(np.log(1e-14), 0, 40001); e = D * np.exp(u)          # logarithmic grid
    f = lambda T: np.sum(np.tanh(e / 2 / T)) * (u[1] - u[0]) / (2 * D) - 1 / J
    lo, hi = np.log(1e-12), np.log(10 * D)
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(np.exp(m)) > 0 else (lo, m)
    return np.exp(lo)
```

```python tests
import numpy as np
for J in (0.2, 0.4):
    check_close(tk(J) / (1.134 * np.exp(-2 / J)), 1, f"J = {J}: T_K = 1.134 D exp(-1/rho J)", tol=0.01)
```

**Line by line.**

- The integral is the same as in BCS theory, and so is the number $1.134=2\ee^{\gamma}/\pi$. Pairing of $c$ with $f$ replaces pairing of $\up$ with $\dn$.
- The sharp transition is an artefact of the mean field. For $N=2$ it becomes a crossover.
:::

:::quiz single
Below the Kondo temperature a lattice of local moments forms a metal with a large Fermi surface. Where does the large mass come from?
- [x] The $f$ level crosses the wide band and mixes weakly with it, giving an almost flat band
- [ ] From the ions
- [ ] From phonons
- [ ] From magnetism
> The slope of the hybridised band at the Fermi level is reduced by a factor of order $T_K/D$.
:::

## 23.5 The t–J model

For $U\gg t$ with holes: no double occupation, hopping $t$ and exchange $J=\frac{4t^2}U$. A hole moving in an antiferromagnet leaves a string of wrong spins behind. In the **self-consistent Born approximation** with spin waves,

$$\Sigma(\mathbf k,\omega)=\sum_{\mathbf q}\frac{|M_{\mathbf{kq}}|^2}{\omega-\omega_{\mathbf q}-\Sigma(\mathbf k-\mathbf q,\omega-\omega_{\mathbf q})},$$

a polaron problem (module 17) with magnons. Vertex corrections nearly vanish by symmetry, and the result agrees with exact diagonalisation: a band of width $\sim2J$ (not $8t$) with its minimum at $(\frac\pi2,\frac\pi2)$, as seen by photoemission in undoped cuprates.

:::quiz multi
Where is Hubbard I a reasonable choice?
- [ ] Sodium
- [x] Mott insulators at high temperature
- [ ] A metal close to the Mott transition at low $T$
- [x] Rare-earth oxides with a localised $4f$ shell
> Its self-energy is that of an isolated atom with all multiplets. It has no quasiparticle peak of the right weight.
:::

## This module on one page

- Hubbard I: atomic $\Sigma$, two bands with weights $1-n_{\bar\sigma}$, $n_{\bar\sigma}$.
- Hubbard III = CPA with frozen partners.
- Gutzwiller: $Z=1-(U/U_c)^2$, $U_c=8|\bar\epsilon|$. Slave bosons: same mean field, extendable.
- Large $N$: $\Sigma_c=V^2/(\omega-\lambda)$, heavy bands.
- Hole in an antiferromagnet: SCBA with magnons.

| Common mistake | Better |
|---|---|
| Counting two electrons per Hubbard band | One, and the number changes with doping |
| Expecting lifetimes from slave-boson mean field | Only fluctuations give them |

## Challenge questions

**1.** On doping a Mott insulator with $x$ holes, how much weight appears just above the Fermi level?

:::answer
$2x$ (for $t\ll U$), not $x$: each empty site can accept an electron of either spin. In a band insulator it would be $x$. This *spectral weight transfer* was seen by X-ray absorption in cuprates.
:::

**2.** Why does large-$N$ theory become exact for $N\to\infty$?

:::answer
Bosonic fields such as $V$ couple to a sum over $N$ species. By the central limit theorem its relative fluctuations are $\sim1/\sqrt N$. The action is $N$ times an $N$-independent function, so the saddle point dominates, and corrections form a series in $1/N$. RPA for $N$ species of electrons is the same idea.
:::

## Plan your project: four views of the Mott transition

Bethe lattice, $D=1$, half filling, $T=0$. Compare quasiparticle weight and gap from second-order perturbation theory, Gutzwiller, Hubbard I, Hubbard III (CPA), and DMFT (IPT values of module 21), for $U=0.5\ldots4$. Also compare double occupancy.

**Plan before you code.** Gap of Hubbard I: $\sqrt{D^2+U^2}-D$. CPA: solve on the real axis with small $\eta$. Second order: $Z^{-1}=1+c\,U^2$ from the slope with bare $G_0$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

e0 = -8 / (3 * np.pi) / 2                                    # kinetic energy per site, both spins: -0.4244
Uc = 8 * abs(e0)
beta = 400.0
iw = 1j * mb.matsubara(beta, 2000)
tau, g = mb.iw_to_tau(mb.bethe(iw), beta, 4000)
S2 = mb.tau_to_iw(g**2 * g[::-1], beta, 2)                   # second order for U = 1
c = -(S2[0].imag / iw[0].imag)

w = np.linspace(0, 4, 4001)
def cpa_gap(U):
    z = w + 1e-3j; S = np.zeros_like(z) - 0.2j
    for _ in range(4000):
        G = mb.bethe(z - S); cav = 1 / G + S
        G = 0.5 / (cav - U / 2) + 0.5 / (cav + U / 2)
        S = 0.5 * S + 0.5 * (cav - 1 / G)
    A = -mb.bethe(z - S).imag / np.pi
    return 2 * w[A > 0.02][0], A[0]

e = np.linspace(-1, 1, 20001); r = 2 / np.pi * np.sqrt(1 - e * e) * (e[1] - e[0])
def docc_h1(U):                                              # occupied part: lower band; d from <n n> = 1/4 + sum Sigma' G / U
    E = np.sqrt(e * e + U * U)
    lo = (e - E) / 2; Z = 0.5 * (1 - e / E)                  # pole and weight of the lower Hubbard band
    return 0.25 + np.sum(r * Z * U * U / 4 / lo) / U

dm = {1.0: (0.745, 0), 2.0: (0.358, 0), 3.0: (0.096, 0), 3.5: (0, 1.44), 4.0: (0, 2.02)}
print(f"Gutzwiller Uc = {Uc:.3f} D;  second order: 1/Z = 1 + {c:.3f} U^2")
print("        quasiparticle weight Z                   gap                        double occupancy")
print(" U/D   2nd order  Gutzwiller  DMFT(IPT)    Hubbard I   Hubbard III  DMFT    Gutzwiller  Hubbard I")
for U in (0.5, 1.0, 2.0, 3.0, 3.5, 4.0):
    z = max(0, 1 - (U / Uc) ** 2); d = max(0, 0.25 * (1 - U / Uc))
    a, b = dm.get(U, (None, None)); f = lambda x: "  -  " if x is None else f"{x:5.3f}"
    gap3, A0 = cpa_gap(U)
    print(f"{U:4.1f}    {1/(1+c*U*U):6.3f}     {z:6.3f}      {f(a)}       {np.sqrt(1+U*U)-1:6.3f}      {gap3 if A0 < 0.02 else 0:6.3f}     {f(b)}     {d:6.4f}     {docc_h1(U):6.4f}")
```

The program prints:

```text
Gutzwiller Uc = 3.395 D;  second order: 1/Z = 1 + 0.327 U^2
        quasiparticle weight Z                   gap                        double occupancy
 U/D   2nd order  Gutzwiller  DMFT(IPT)    Hubbard I   Hubbard III  DMFT    Gutzwiller  Hubbard I
 0.5     0.924      0.978        -          0.118       0.000       -       0.2132     0.0581
 1.0     0.753      0.913      0.745        0.414       0.000     0.000     0.1764     0.0234
 2.0     0.433      0.653      0.358        1.236       0.740     0.000     0.1027     0.0072
 3.0     0.254      0.219      0.096        2.162       1.682     0.000     0.0291     0.0033
 3.5     0.200      0.000      0.000        2.640       2.168     1.440     0.0000     0.0025
 4.0     0.160      0.000      0.000        3.123       2.656     2.020     0.0000     0.0019
```

**Line by line.**

- Second order overestimates $Z$ at large $U$ (no transition), Gutzwiller at small and moderate $U$: it has no collisions, so $Z$ starts as $1-(U/U_c)^2$ with too small a coefficient.
- Gutzwiller's $U_c=3.4D$ is close to the DMFT value of about 3.0 (3.3 with IPT).
- Hubbard I has a gap at every $U$, Hubbard III from about $U=D$ on, DMFT only beyond its $U_{c1}$. In the paramagnetic metal between, coherent quasiparticles sit *inside* the gap that Hubbard III already sees.
- Gutzwiller's insulator has no double occupancy at all. In Hubbard I virtual hops keep $d>0$, as they should: they produce the exchange $J$.
- No simple theory is right everywhere. DMFT interpolates between the correct corners of each.
:::

**Going further.** Combine Gutzwiller's quasiparticles with the Hubbard I background ("Hubbard I + slave boson") and compare with the DMFT spectra.

## The research frontier

RISB and "ghost" Gutzwiller methods add auxiliary orbitals and recover Hubbard bands at a cost far below DMFT. Heavy bands in twisted bilayer graphene are now modelled as topological heavy fermions with a large-$N$ mean field.

**Read next.** Module 24: where quasiparticles disappear altogether.

## Sixteen books, one chapter

:::merge
all: Starting from atoms or constrained particles gives split or heavy bands without perturbation theory in U.
mahan 6:23.1,23.2,23.5 | covers the Hubbard and t–J models with several approximations.
bruus 9:23.1 | derives Hubbard bands and the Coulomb blockade by equation of motion.
coleman 17:23.4; 18:23.3,23.4 | is unmatched on heavy electrons, slave bosons and topological Kondo insulators.
economou 13:23.1 | compares approximations for the Hubbard model.
stefanucci 2:23.1,23.2 | solves small Hubbard systems exactly and explains Brinkman–Rice.
martin 3:23.1; 6:23.2; 8:23.2; 19:23.4 | links Gutzwiller functions, functionals and real d and f systems.
altland 2:23.5 | derives the t–J model.
auerbach 3:23.5 | derives the t–J model; its last chapter treats a hole in a magnet.
fradkin 2:23.1 | discusses the strong-coupling limit.
differ: Uc in units of |ε̄| with or without spin; J/N or J in large-N models.
:::

**Further reading on this topic**

:::books
coleman | Chapters 17 and 18 | Heavy fermions
hewson | Chapter on slave bosons | Large N in detail
:::
