---
title: "Anderson Impurity and Kondo Effect"
part: Part IV · Strong Correlation
focus: ★★★ Core
time: 9 h
summary: One interacting level in a metal. Regimes of the Anderson model; mean-field moments and their failure; perturbation theory in U around the symmetric point; the Kondo resonance and Friedel's sum rule; from Anderson to Kondo; Kondo's logarithm and poor man's scaling; the self-energy at low energy; Wilson's numerical renormalisation group; and dots and adatoms. Project - a numerical renormalisation group program.
tag: Scenario 11. Weak at high energy, strong at low energy, and a Fermi liquid in the end.
first: 1,2,3,5
---

A single iron atom in gold makes the resistance *rise* on cooling. Jun Kondo explained the rise in 1964, and it took ten years more until Wilson found out how it ends. The problem returned with quantum dots, and as the engine inside dynamical mean-field theory. It is the simplest system where a small parameter grows large by itself.

:::start
plain: One stubborn person in a hall of dancers spins on the spot. At high temperature nobody cares. As the hall calms down, dancer after dancer is drawn in to pair up with the spinner, until a large crowd holds him still. The crowd is much larger than one person, and it forms at a very low temperature.
can: find the regimes of the Anderson model
can: calculate the Kondo temperature
can: write a renormalisation-group program
words: Kondo effect, Kondo temperature, local moment, Kondo resonance, poor man's scaling, numerical renormalisation group, Schrieffer–Wolff transformation, impurity entropy
:::

## 20.1 The model

$$H=\sum_{\sigma}\epsilon_dn_{d\sigma}+Un_{d\up}n_{d\dn}+\sum_{k\sigma}\epsilon_kn_{k\sigma}+V\sum_{k\sigma}(c^\dagger_{k\sigma}d_\sigma+\text{h.c.}),\qquad\Gamma=\pi\rho V^2 .$$

(In this module $\Gamma$ is the *half* width.) The hybridisation part is module 7. The new part is $\Sigma_U$:

$$G_d(\omega)=\frac1{\omega-\epsilon_d+\ii\Gamma-\Sigma_U(\omega)} .$$

| Regime | Condition | Physics |
|---|---|---|
| empty/full | $\epsilon_d\gg\Gamma$ or $\epsilon_d+U\ll-\Gamma$ | nothing |
| mixed valence | $\lvert\epsilon_d\rvert\lesssim\Gamma$ | charge fluctuates |
| local moment | $\epsilon_d\ll-\Gamma$, $\epsilon_d+U\gg\Gamma$ | one spin → Kondo |

Mean-field theory (Anderson 1961) gives a moment if $U\rho_d(0)>1$, i.e. $U>\pi\Gamma$ in the symmetric case. It finds two peaks at $\pm U/2$. But the moment is an artefact at $T\to0$: a single spin can flip, and it does.

## 20.2 Perturbation theory in U

At the symmetric point $\epsilon_d=-U/2$ second order (module 10) with $G_0=\frac1{\omega+\ii\Gamma\,\mathrm{sgn}}$ gives for small $\omega$ (Yamada and Yosida)

$$\Sigma(\omega)-\frac U2=-\left(3-\frac{\pi^2}4\right)u^2\,\omega-\ii\,\frac{u^2}{2}\,\frac{\omega^2}{\Gamma}+\dots,\qquad u=\frac{U}{\pi\Gamma},$$

a *local Fermi liquid*. The series converges for all $U$. At larger $\omega$ second order also yields the two atomic peaks: three peaks altogether, as in the exact solution. The central one is the **Kondo resonance** (Abrikosov–Suhl). Since $\Im\Sigma(0)=0$, its height is fixed: $A_d(0)=\frac{1}{\pi\Gamma}$ for *every* $U$ (Friedel's sum rule). Only the width shrinks, to $Z\Gamma\sim T_K$.

:::widget kondo
:::

:::exercise The Yamada coefficient
Evaluate second order numerically on the Matsubara axis at $T\to0$: $\Sigma(\ii\omega)=-U^2\int\dd\tau\,\ee^{\ii\omega\tau}G_0(\tau)^2G_0(-\tau)$ with $G_0(\tau)=-\frac{1}{\pi}\int_0^\infty\frac{\Gamma\,\ee^{-x\tau}}{x^2+\Gamma^2}\dd x$ for $\tau>0$, and $G_0(-\tau)=-G_0(\tau)$. Write `slope(U, Gamma)` $=-\frac{\Im\Sigma(\ii\omega)}{\omega}$ for $\omega\to0$: $\ 2U^2\int_0^\infty\tau\,|G_0(\tau)|^3\dd\tau$.

```python starter
import numpy as np

def slope(U, Gamma):
    return U**2 / (np.pi * Gamma) ** 2
```

```python solution
import numpy as np

def slope(U, Gamma):
    s = np.linspace(-14, 9, 1200)                       # tau = exp(s) / Gamma
    tau = np.exp(s) / Gamma
    y = np.linspace(-16, 16, 3000); x = np.exp(y) * Gamma
    w = (y[1] - y[0]) * x * Gamma / (x**2 + Gamma**2) / np.pi
    g = np.exp(-np.outer(tau, x)) @ w
    return 2 * U**2 * np.sum(tau * g**3 * tau) * (s[1] - s[0])
```

```python tests
import numpy as np
c = 3 - np.pi**2 / 4
check_close(slope(np.pi, 1.0), c, "3 - pi^2/4 = 0.5326", tol=2e-3)
check_close(slope(1.0, 0.25), c * (1 / (np.pi * 0.25)) ** 2, "scales with (U/pi Gamma)^2", tol=2e-3)
```

**Line by line.**

- Logarithmic grids in $\tau$ and $x$: at $T=0$ the function decays only as $\frac{1}{\pi\Gamma\tau}$.
- `tau * ... * tau`: one factor from the formula, one from $\dd\tau=\tau\,\dd s$.
- So $Z=\frac{1}{1+0.53u^2}$: a good description up to $U\approx\pi\Gamma$. For large $U$ the exact $Z$ falls exponentially.
:::

:::quiz single
In the symmetric Anderson model at $T=0$ the interaction is doubled. The height of the density of states at the Fermi level
- [ ] doubles
- [x] doesn't change
- [ ] halves
- [ ] goes to zero
> Friedel's sum rule fixes it at $1/\pi\Gamma$. Only the width of the peak shrinks.
:::

## 20.3 The Kondo model

For large $U$ remove the empty and doubly occupied states by second-order perturbation theory (**Schrieffer–Wolff**):

$$H_K=\sum\epsilon_kn_k+J\,\mathbf S\cdot\mathbf s(0),\qquad J=2V^2\left(\frac{1}{|\epsilon_d|}+\frac1{\epsilon_d+U}\right)>0 .$$

Antiferromagnetic. Scattering off the spin in second Born approximation contains particle and hole intermediate states. For a potential they cancel. For a spin the *order of spin flips* matters, since $[S_i,S_j]\ne0$, and a logarithm is left:

$$\rho\propto J^2\left[1+2J\rho_0\ln\frac{D}{T}+\dots\right].$$

The resistance rises on cooling. With the phonon part $T^5$ it has a minimum.

## 20.4 Poor man's scaling

Reduce the band edge $D$ step by step, and correct $J$ so that low-energy physics stays the same (Anderson 1970):

$$\frac{\dd g}{\dd\ln D}=-g^2+\frac{g^3}2,\qquad g=\rho_0J .$$

Antiferromagnetic $g$ **grows** as the energy falls (asymptotic freedom, like quarks). It gets of order one at the **Kondo temperature**

$$k_BT_K\approx D\sqrt{g}\,\ee^{-1/g}\ \text{(Kondo)},\qquad k_BT_K\approx\sqrt{\frac{\Gamma U}2}\,\ee^{-\pi U/8\Gamma+\pi\Gamma/2U}\ \text{(symmetric Anderson)}.$$

Below $T_K$ the spin is bound in a singlet with a cloud of electrons of size $\hbar v_F/k_BT_K$, thousands of ångströms.

:::exercise Follow the flow
Write `kondo_scale(g0)` that integrates $\frac{\dd g}{\dd l}=g^2-\frac{g^3}{2}$ with $l=\ln(D_0/D)$ from $g_0$ to $g=1$ and returns $T_K/D_0=\ee^{-l}$.

```python starter
import numpy as np

def kondo_scale(g0):
    return np.exp(-1 / g0)
```

```python solution
import numpy as np

def kondo_scale(g0):
    g = np.exp(np.linspace(np.log(g0), 0, 20001))
    f = 1 / (g - g * g / 2)                             # dl = dg/(g^2 - g^3/2), with dg = g d(ln g)
    h = np.log(1 / g0) / 20000
    return np.exp(-h * (f.sum() - (f[0] + f[-1]) / 2))
```

```python tests
import numpy as np
a, b = kondo_scale(0.1), kondo_scale(0.05)
form = lambda g: np.sqrt(g) * np.exp(-1 / g)
check_close(np.log(a / b), np.log(form(0.1) / form(0.05)), "exponential with the square-root prefactor", tol=0.03)
check(a < 1e-4, "a tiny scale from a modest coupling")
```

**Line by line.**

- The integral is dominated by small $g$, where the flow is slow: $l\approx\frac1{g_0}$.
- No perturbation theory in $g_0$ can give $\ee^{-1/g_0}$: every Taylor coefficient is zero. Same mathematics as in BCS theory.
:::

:::quiz single
The coupling $\rho_0J$ is reduced from 0.2 to 0.1. The Kondo temperature falls by a factor of about
- [ ] 2
- [ ] 4
- [x] 200
- [ ] 10 000
> $\ee^{-1/g}$: $\ee^{-5}$ against $\ee^{-10}$ is 148, and the square root of $g$ adds a factor of 1.4.
:::

## 20.5 Wilson's solution

Scaling tells where the coupling becomes strong, but not what happens then. Wilson (1975) discretised the band logarithmically in intervals $D\Lambda^{-n}$ and mapped it on a chain whose hoppings fall as $\Lambda^{-n/2}$. Add one site after another, diagonalise, keep the lowest few hundred states. Each step lowers the energy scale by $\sqrt\Lambda$. The impurity's **entropy** shows the story: $\ln4$ (free orbital) $\to\ln2$ (local moment) $\to0$ (singlet).

The low-energy result is a Fermi liquid with **Wilson ratio** $R=\frac{\chi/\chi_0}{\gamma/\gamma_0}=2$, for non-interacting electrons 1.

:::quiz multi
At $T\ll T_K$ in the symmetric Anderson model with large $U$:
- [ ] the density of states of the impurity at $E_F$ is zero
- [x] the impurity spin is screened
- [x] $\Im\Sigma(\omega=0)=0$
- [x] electrons at the Fermi level scatter with the largest possible phase shift, $\pi/2$
> The density of states at $E_F$ is the *maximum* allowed, $1/\pi\Gamma$. In a bulk metal this means maximal resistance; in a quantum dot between leads maximal conductance.
:::

## 20.6 Where to find it

- **Quantum dots** with an odd number of electrons: conductance rises to $2e^2/h$ below $T_K$, although charging energy should block the current.
- **Magnetic adatoms** seen by tunnelling microscopes: a Fano line of width $\sim T_K$.
- **Heavy fermions**: a lattice of such spins (module 23).
- **DMFT**: every site of a correlated solid is such an impurity (module 21).

:::quiz single
A dot with $\Gamma=0.2$ meV, $U=2$ meV (symmetric): what is $T_K$ from the formula?
- [ ] 2 K
- [x] About 0.12 K
- [ ] 10 μK
- [ ] 20 K
> $\sqrt{0.2}\,$meV $=0.447$ meV, exponent $-\frac{\pi\cdot10}{8}+\frac{\pi}{20}=-3.93+0.16=-3.77$: factor 0.023. So 0.0103 meV, or 0.12 K. Tuning $\Gamma$ to 0.4 meV raises it to about 1.4 K.
:::

## This module on one page

- $G_d=[\omega-\epsilon_d+\ii\Gamma-\Sigma_U]^{-1}$. Moment regime for $\epsilon_d\ll-\Gamma\ll\epsilon_d+U$.
- Small $u=U/\pi\Gamma$: $Z^{-1}=1+0.53u^2$. Height at $E_F$ fixed at $1/\pi\Gamma$.
- $J=2V^2(\dots)$, $g$ grows on cooling, $T_K\sim\ee^{-1/g}$.
- NRG: logarithmic chain, entropy $\ln4\to\ln2\to0$.
- End point: local Fermi liquid, Wilson ratio 2.

| Common mistake | Better |
|---|---|
| Mean-field moment at $T=0$ | A single spin is screened |
| Γ as full or half width in $T_K$ | A factor 2 in the exponent! Check |

## Challenge questions

**1.** Why does ferromagnetic exchange ($J<0$) give no Kondo effect?

:::answer
$\dd g/\dd l=g^2>0$, so a negative $g$ flows to $0^-$: the spin becomes free at low energy. $\rho$ falls logarithmically. The sign of $J$ from Schrieffer–Wolff is always antiferromagnetic, ferromagnetic coupling arises from direct exchange or in multi-orbital dots.
:::

**2.** How does the conductance of a dot become $2e^2/h$ below $T_K$?

:::answer
At $T=0$ $\Im\Sigma_U(0)=0$, so transport at $E_F$ is elastic, and the Landauer formula holds with $T=\frac{4\Gamma_L\Gamma_R}{(\Gamma_L+\Gamma_R)^2}\sin^2\delta$. Friedel's rule gives $\delta=\frac{\pi n_d}{2}=\frac\pi2$ for one electron. With equal leads $T=1$ per spin.
:::

## Plan your project: a numerical renormalisation group

Program Wilson's method for the symmetric Anderson model with $D=1$, $\Gamma=0.04$, and $U=0.2,0.4,0.6$ ($\Lambda=3$). Print the impurity entropy and $T\chi$ against $T$, extract $T_K$ from $T_K\chi(T_K)=0.0701$ and compare with the formula.

**Plan before you code.** Chain: $H_{N+1}=\sqrt\Lambda H_N+\xi_N\sum(f^\dagger_Nf_{N+1}+\text{h.c.})$. Blocks labelled by charge and $2S_z$. Subtract the same chain without impurity.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from collections import defaultdict

LAM, KEEP = 3.0, 350
ALAM = 0.5 * np.log(LAM) * (LAM + 1) / (LAM - 1)              # corrects the hybridisation for the discrete band
SITE = [(0, 0), (1, 1), (1, -1), (2, 0)]                       # charge, 2Sz of |0>, |up>, |dn>, |up dn>
FUP = {(1, 0): 1.0, (3, 2): 1.0}                               # <a| f_up^+ |b> on one site
FDN = {(2, 0): 1.0, (3, 1): -1.0}                              # |up dn> = f_up^+ f_dn^+ |0>

def xi(n):                                                     # hoppings of the Wilson chain, flat band
    L = LAM
    return (1 + 1 / L) * (1 - L ** (-n - 1)) / 2 / np.sqrt((1 - L ** (-2 * n - 1)) * (1 - L ** (-2 * n - 3)))

def add_site(E, F, scale, hop):
    """E[q] energies of block q; F[s][q] = <q + (1, s)| f^+ |q> of the last site. Couple one more site."""
    blocks = defaultdict(list)
    for q in E:
        for a, (c, s) in enumerate(SITE):
            blocks[(q[0] + c, q[1] + s)].append((q, a))
    new = {}
    for Q, parts in blocks.items():
        off = np.cumsum([0] + [len(E[q]) for q, a in parts])
        H = np.zeros((off[-1],) * 2)
        where = {p: i for i, p in enumerate(parts)}
        for i, (q, a) in enumerate(parts):
            H[off[i]:off[i+1], off[i]:off[i+1]] = np.diag(scale * E[q])
            for s, f in ((1, FUP), (-1, FDN)):                 # f_N^+ f_{N+1}: new site loses an electron, old part gains one
                for (hi, lo), v in f.items():
                    if a == hi and (q[0] + 1, q[1] + s) in E:
                        p = ((q[0] + 1, q[1] + s), lo)
                        if p in where:
                            j = where[p]; sign = -1.0 if q[0] % 2 else 1.0
                            M = hop * sign * v * F[s][q]
                            H[off[j]:off[j+1], off[i]:off[i+1]] += M
                            H[off[i]:off[i+1], off[j]:off[j+1]] += M.T
        e, v = np.linalg.eigh(H)
        new[Q] = (e, v, parts, off)
    e0 = min(x[0][0] for x in new.values())
    allE = np.sort(np.concatenate([x[0] - e0 for x in new.values()]))
    cut = allE[KEEP] if len(allE) > KEEP else np.inf
    E2 = {Q: x[0] - e0 for Q, x in new.items()}
    keep = {Q: int(np.sum(E2[Q] < cut)) for Q in E2}
    F2 = {1: {}, -1: {}}
    for Q, (e, v, parts, off) in new.items():
        for s, f in ((1, FUP), (-1, FDN)):
            R = (Q[0] + 1, Q[1] + s)
            if R not in new or not keep[Q] or not keep[R]: continue
            _, vr, pr, offr = new[R]; wr = {p: i for i, p in enumerate(pr)}
            M = np.zeros((keep[R], keep[Q]))
            for i, (q, a) in enumerate(parts):
                for (hi, lo), x in f.items():
                    if a == lo and (q, hi) in wr:              # f^+ of the new site passes the old electrons
                        j = wr[(q, hi)]; sign = -1.0 if q[0] % 2 else 1.0
                        M += sign * x * vr[offr[j]:offr[j+1], :keep[R]].T @ v[off[i]:off[i+1], :keep[Q]]
            F2[s][R[0] - 1, R[1] - s] = M
    return E2, {Q: E2[Q][:keep[Q]] for Q in E2 if keep[Q]}, F2

def thermo(E, bbar):                                           # entropy and T chi from all states
    e = np.concatenate(list(E.values())); s = np.concatenate([np.full(len(v), Q[1] / 2) for Q, v in E.items()])
    p = np.exp(-bbar * e); Z = p.sum(); p /= Z
    return np.log(Z) + bbar * p @ e, p @ s**2 - (p @ s) ** 2

def run(U, Gamma, steps=44):
    out = []
    pref = (1 + 1 / LAM) / 2; unit = pref * np.sqrt(LAM)       # energy unit of the first step
    first = lambda e: {Q: np.array(v) for Q, v in e.items()}
    if U is None:                                              # bare chain: start with site 0
        E = first({(0, 0): [0.0], (1, 1): [0.0], (1, -1): [0.0], (2, 0): [0.0]})
    else:
        E = first({(0, 0): [U / 2 / unit], (1, 1): [0.0], (1, -1): [0.0], (2, 0): [U / 2 / unit]})
    one = np.ones((1, 1))
    F = {1: {(0, 0): one, (1, -1): one}, -1: {(0, 0): one, (1, 1): -one}}
    if U is not None:                                          # couple the impurity to site 0 of the chain
        full, E, F = add_site(E, F, 1.0, np.sqrt(2 * Gamma * ALAM / np.pi) / unit)
    for n in range(steps):
        full, E, F = add_site(E, F, np.sqrt(LAM), xi(n) / pref)
        out.append(thermo(full, 0.8))
    T = pref * LAM ** (-np.arange(steps) / 2) / 0.8
    return T, np.array(out)

G = 0.04
T, free = run(None, G)
print("  U     T_K from chi      formula       ratio")
curves = {}
for U in (0.2, 0.4, 0.6):
    _, full = run(U, G)
    d = full - free
    d = (d[1:] + d[:-1]) / 2; t = np.sqrt(T[1:] * T[:-1])      # average even and odd chains
    curves[U] = d
    i = np.where(d[:, 1] < 0.0701)[0]; i = i[i > 3][0]
    x = np.log(t[i-1]) + (d[i-1, 1] - 0.0701) / (d[i-1, 1] - d[i, 1]) * np.log(t[i] / t[i-1])
    f = np.sqrt(G * U / 2) * np.exp(-np.pi * U / 8 / G + np.pi * G / 2 / U)
    print(f"{U:4.1f}    {np.exp(x):.3e}      {f:.3e}     {np.exp(x)/f:.2f}")
print("\nU = 0.6:   T        entropy / ln 2     T chi    (free spin: 1 and 0.25)")
for i in range(1, 42, 4):
    print(f"       {t[i]:.2e}     {curves[0.6][i,0]/np.log(2):7.3f}        {curves[0.6][i,1]:7.4f}")
```

The program prints:

```text
  U     T_K from chi      formula       ratio
 0.2    4.827e-03      1.215e-02     0.40
 0.4    8.050e-04      2.062e-03     0.39
 0.6    1.262e-04      3.364e-04     0.38

U = 0.6:   T        entropy / ln 2     T chi    (free spin: 1 and 0.25)
       3.66e-01       1.800         0.1640
       4.06e-02       1.052         0.2021
       4.51e-03       0.957         0.1779
       5.01e-04       0.807         0.1238
       5.57e-05       0.346         0.0402
       6.19e-06       0.049         0.0052
       6.88e-07       0.005         0.0006
       7.64e-08       0.001         0.0001
       8.49e-09       0.000         0.0000
       9.44e-10       0.000         0.0000
       1.05e-10       0.000         0.0000
```

**Line by line.**

- `SITE`, `FUP`, `FDN` describe one orbital. The minus sign in `FDN` is the fermion sign for passing the up electron.
- `add_site` builds all blocks with one more site. `F` holds the matrix elements of the last site, needed for the next hop. The sign $(-1)^{Q}$ passes the new operator through the old electrons.
- After each step the energies are shifted and cut to the lowest `KEEP` states. Rescaling by $\sqrt\Lambda$ keeps them of order 1.
- `thermo` is evaluated at the temperature that belongs to the chain length. Subtracting the bare chain leaves the impurity's share. Even and odd lengths differ systematically, so we average.
- The entropy falls from near $\ln4$ at high $T$ to a plateau at $\ln2$, the free spin, and to zero at $T_K$. The susceptibility $T\chi$ rises towards 1/4, the value of a free spin, reaches 0.20, and then falls to 0.
- $T_K$ falls by more than a factor of 40 as $U$ triples and follows the exponential formula. The nearly constant ratio of about 0.4 comes from the definition: with $T_K\chi=0.0701$ theory gives 0.41.
:::

**Going further.** Compute $\Sigma_U$ from the ratio of two spectral functions, $\Sigma_U=U\frac{\langle\langle n_\dn d_\up;d_\up^\dagger\rangle\rangle}{\langle\langle d_\up;d_\up^\dagger\rangle\rangle}$ (Bulla's trick).

## The research frontier

Kondo physics with topological surface states, in twisted graphene (localised orbitals in a sea of Dirac electrons), and multichannel versions with fractional entropy measured in quantum dots.

**Read next.** Module 21: a solid made of impurities.

## Sixteen books, one chapter

:::merge
all: A localised spin in a metal is screened below an exponentially small temperature, where perturbation theory fails.
mattuck 18:20.3,20.4 | follows Abrikosov's diagrams with pseudo-fermions, step by step.
mahan 6:20.1,20.2,20.3 | has the Anderson and Kondo models with exact statements.
bruus 10:20.3,20.6; 9:20.1 | explains the effect in quantum dots.
coleman 16:20.1,20.3,20.4,20.5 | is the best textbook chapter on the subject.
altland 6:20.4 | derives poor man's scaling.
economou 13:20.1,20.3 | closes the book with this problem.
stefanucci 2:20.1 | sets up the impurity model for later use.
martin 18:20.2,20.5 | treats impurity solvers, including NRG, for use in DMFT.
differ: Γ (half or full width), J with or without a factor 2, and at least five definitions of T_K. Ratios within a definition are universal.
:::

**Further reading on this topic**

:::books
hewson | The whole book | All methods, exact solutions included
bulla | The review | How to build a modern NRG code
:::
