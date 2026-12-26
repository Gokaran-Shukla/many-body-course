---
title: "Spin Fluctuations and FLEX"
part: Part II · Self-Energies, One by One
focus: ★★ Important
time: 7 h
summary: Electrons that exchange magnetic fluctuations. The transverse and longitudinal spin channels; Stoner enhancement and paramagnons; the FLEX self-energy; hot spots and the precursor of a gap; mass enhancement near a magnetic transition; the two-particle self-consistent theory; and pairing by spin fluctuations. Project - FLEX for the two-dimensional Hubbard model.
tag: Scenario 7. Close to a magnetic instability the medium answers with spin, and the self-energy becomes hot at special points.
first: 1,2,3,5
---

Electrons polarise not only the charge but also the spin of their surroundings. Near a magnetic transition the spin response is large and slow, and then it dominates the self-energy. This is the physics of palladium, of heavy-fermion metals near quantum critical points, and of doped antiferromagnets.

:::start
plain: In a crowd that is about to start dancing, a single person moving to the rhythm pulls others along for a while. The closer the crowd is to dancing by itself, the longer and wider the ripples. A walker in such a crowd is slowed down a lot.
can: calculate the Stoner enhancement
can: write the FLEX self-energy and explain hot spots
can: use sum rules to fix an effective interaction
words: spin fluctuation, paramagnon, Stoner enhancement, FLEX, hot spot, pseudogap, correlation length, TPSC
:::

## 14.1 The recipe

| | |
|---|---|
| **Scenario** | Hubbard-like repulsion near a magnetic instability |
| **Diagram** | electron line plus a wavy line for a spin (and charge) fluctuation |
| **Self-energy** | $\Sigma(k)=\frac1\beta\sum_qV_{\rm eff}(q)\,G(k-q)$ |
| **Interaction** | $V_{\rm eff}=U^2\left[\frac32\chi_s+\frac12\chi_c-\chi_0\right]$, $\ \chi_{s,c}=\dfrac{\chi_0}{1\mp U\chi_0}$ |
| **Valid** | weak to intermediate $U$; qualitative near the transition |

:::feyn An electron emits and reabsorbs a magnetic fluctuation
g 0 1 1 1 ↑
. 1 1
G 1 1 4 1
t 2.5 1.45 ↓
. 4 1
g 4 1 5 1 ↑
W 1 1 4 1 0.7
t 2.5 -0.35 χ⁺⁻
:::

Here $\chi_0(q)=-\frac1\beta\sum_kG(k)G(k+q)>0$ per spin. The factor 3 counts the three directions of the spin. The term $-\chi_0$ removes the second-order bubble, which appears in each series and must be counted once.

## 14.2 Stoner enhancement

The spin series has a *minus* sign in the denominator: repulsion between opposite spins favours polarisation. When $U\chi_0(\mathbf q)$ approaches 1 the response explodes. $S=\frac1{1-U\chi_0}$ is about 10 in palladium. Where $\chi_0$ is largest tells what order threatens: $\mathbf q=0$ ferromagnetism, $\mathbf q=\mathbf Q$ a spin-density wave.

Close to the transition

$$\chi_s(\mathbf Q+\mathbf q,\omega)\approx\frac{\chi_Q}{1+\xi^2q^2-\ii\omega/\omega_{sf}},\qquad\omega_{sf}\propto\xi^{-2}:$$

long-ranged and slow (Millis, Monien and Pines). An overdamped mode of low energy, a **paramagnon**.

:::widget stoner
:::

:::quiz single
Palladium has a Stoner enhancement of about 10. What does that say about $U\chi_0$?
- [ ] It is 1.1
- [ ] It is 10
- [ ] It is 0.1
- [x] It is about 0.9
> $1/(1-x)=10$ gives $x=0.9$: just below the transition. A few per cent of iron makes the alloy magnetic.
:::

## 14.3 Hot spots

A fluctuation with momentum $\mathbf Q$ connects $\mathbf k$ and $\mathbf k+\mathbf Q$. If *both* lie on the Fermi surface, scattering is strong: **hot spots**. In a slow and long-ranged field one can treat the fluctuation as static and gets

$$\Sigma(\mathbf k,\omega)\approx\frac{\Delta^2}{\omega-\epsilon_{\mathbf k+\mathbf Q}+\ii v_F/\xi},\qquad\Delta^2\sim U^2\langle S^2\rangle ,$$

the antiferromagnetic self-energy of module 9, broadened. If $\xi>\xi_{th}=\hbar v_F/\pi T$, the thermal de Broglie wavelength, a dip opens in the spectrum although there is no order: a **pseudogap** (Vilk and Tremblay).

:::quiz single
Near a ferromagnetic transition in three dimensions the effective mass
- [ ] goes to zero
- [ ] becomes negative
- [ ] stays constant
- [x] grows, like $\ln S$ with the Stoner factor
> $\frac{m^*}m\approx1+\frac92\ln\!\left(1+\frac{S}{12}\right)$ in the simplest paramagnon model (with cutoffs depending on the material). Even at the transition only a logarithm. In two dimensions the divergence is stronger.
:::

## 14.4 FLEX

The **fluctuation exchange approximation** (Bickers and Scalapino, 1989) uses these formulas with fully self-consistent $G$. It comes from a functional, so it conserves particle number and momentum. In imaginary time and real space it costs a few Fourier transforms per iteration:

$$G\to\chi_0(\mathbf r,\tau)=G(\mathbf r,\tau)G(\mathbf r,\beta-\tau)\to V_{\rm eff}(\mathbf q,\ii\nu)\to\Sigma(\mathbf r,\tau)=V_{\rm eff}(\mathbf r,\tau)\,G(\mathbf r,\tau).$$

FLEX gives antiferromagnetic fluctuations of the right form, $d$-wave pairing in doped systems, and linear resistivity near the critical point. It violates the local Pauli principle, and because of missing vertex corrections shows *no* pseudogap where exact methods do.

## 14.5 Sum rules instead: TPSC

The exact response functions obey

$$\frac1{\beta N}\sum_q2\chi_s(q)=n-2\langle n_\up n_\dn\rangle,\qquad\frac1{\beta N}\sum_q2\chi_c(q)=n+2\langle n_\up n_\dn\rangle-n^2 ,$$

as a consequence of Pauli's principle. The **two-particle self-consistent** theory uses *different* effective interactions $U_{sp}$ and $U_{ch}$ in the two channels and fixes them by these equations, with $U_{sp}=U\frac{\langle n_\up n_\dn\rangle}{\langle n_\up\rangle\langle n_\dn\rangle}$. $U_{sp}$ is smaller than $U$ and saturates, like Kanamori's. The theory respects the Mermin–Wagner theorem, and it has a pseudogap.

:::exercise TPSC in one equation
For a given list of $\chi_0(q)$ values (all $\mathbf q$ and $\ii\nu$) with weight $w=\frac{1}{\beta N}$ each, in the convention of section 14.1 (per spin, so that $\chi_s^{\rm TPSC}=\frac{2\chi_0}{1-U_{sp}\chi_0}$), solve $w\sum\frac{2\chi_0}{1-U_{sp}\chi_0}=n-\frac{U_{sp}}{U}\frac{n^2}{2}$ for $U_{sp}$ by bisection.

```python starter
import numpy as np

def usp(chi0, w, n, U):
    return U
```

```python solution
import numpy as np

def usp(chi0, w, n, U):
    f = lambda x: w * np.sum(2 * chi0 / (1 - x * chi0)) - n + x / U * n * n / 2      # rises with x
    lo, hi = 0.0, 1 / chi0.max() * (1 - 1e-12)
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if f(m) > 0 else (m, hi)
    return lo
```

```python tests
import numpy as np
rng = np.random.default_rng(0)
chi = 0.05 + 0.25 * rng.random(4000)
w = (1 - 0.5) / np.sum(2 * chi)                          # free electrons at n = 1: sum = n - n^2/2
check_close(usp(chi, w, 1.0, 1e-4) / 1e-4, 1, "tiny U: U_sp = U", tol=1e-3)
a = [usp(chi, w, 1.0, U) for U in (1, 4, 1000.0)]
check(a[0] < a[1] < a[2], "grows with U")
check(a[2] < 1 / chi.max(), "but never reaches the Stoner instability")
check(usp(chi, w, 1.0, 4.0) < 4.0, "smaller than the bare U")
```

**Line by line.**

- The left side diverges at $U_{sp}=1/\chi_0^{\max}$, the right side is finite. So a solution always exists *below* the instability: no order at finite temperature, as it should be in two dimensions.
- One scalar equation replaces the bare $U$. That is the whole trick.
:::

## 14.6 Pairing by repulsion

$V_{\rm eff}$ is repulsive at all $\mathbf q$ and strongest at $\mathbf Q=(\pi,\pi)$. In the gap equation $\Delta_{\mathbf k}=-\sum V(\mathbf k-\mathbf k')\frac{\Delta_{\mathbf k'}}{2E_{\mathbf k'}}$ a repulsion helps if $\Delta$ *changes sign* between $\mathbf k$ and $\mathbf k+\mathbf Q$. On the square lattice: $\Delta\propto\cos k_x-\cos k_y$, a $d$ wave, as found in the cuprates.

:::exercise Which symmetry wins?
On an $n\times n$ grid let $V(\mathbf q)=\frac{1}{1+\xi^2\,[2+\cos q_x+\cos q_y]\cdot2}$ (peak at $\mathbf Q$). Take points on the Fermi line $\cos k_x+\cos k_y=0$. Write `best(xi)` that returns the most negative eigenvalue of the matrix $V(\mathbf k-\mathbf k')/M$ on this line and the overlap of its vector with the normalised $\cos k_x-\cos k_y$.

```python starter
import numpy as np

def fermi_line(m=40):
    s = (np.arange(m) + 0.5) / m * np.pi
    return np.concatenate([np.c_[s, np.pi - s], np.c_[-s, np.pi - s], np.c_[s, s - np.pi], np.c_[-s, s - np.pi]])

def best(xi):
    return 0.0, 0.0
```

```python solution
import numpy as np

def fermi_line(m=40):
    s = (np.arange(m) + 0.5) / m * np.pi
    return np.concatenate([np.c_[s, np.pi - s], np.c_[-s, np.pi - s], np.c_[s, s - np.pi], np.c_[-s, s - np.pi]])

def best(xi):
    k = fermi_line()
    q = k[:, None] - k[None]
    V = 1 / (1 + 2 * xi**2 * (2 + np.cos(q[..., 0]) + np.cos(q[..., 1])))
    e, v = np.linalg.eigh(V / len(k))
    d = np.cos(k[:, 0]) - np.cos(k[:, 1])
    return e[0], abs(v[:, 0] @ d) / np.linalg.norm(d)
```

```python tests
e, o = best(2.0)
check(e < -1e-3, "a repulsive interaction has an attractive channel")
check(o > 0.9, "its shape is close to cos kx - cos ky")
check(abs(best(0.3)[0]) < abs(e), "longer correlation length, stronger pairing")
```

**Line by line.**

- A negative eigenvalue of $V$ means attraction in that shape of $\Delta$.
- For $V$ without structure all eigenvalues except one vanish: no pairing.
:::

:::quiz multi
Which statements about the self-energy from spin fluctuations are right?
- [x] It is an electron–boson self-energy with a boson made of the electrons themselves
- [x] Near an antiferromagnetic transition only parts of the Fermi surface suffer
- [ ] Migdal's theorem justifies the neglect of vertex corrections, as for phonons
- [x] It depends strongly on momentum near nesting
> The boson isn't slow compared with the electrons in any controlled way, so vertex corrections aren't small. That is the main weakness of FLEX.
:::

:::quiz single
Pairing by a purely repulsive interaction is possible if
- [ ] the temperature is high
- [x] the gap has opposite signs on parts of the Fermi surface connected by strong scattering
- [ ] the electrons are bosons
- [ ] phonons help
> The minus sign of the repulsion is compensated by the sign change of the gap.
:::

## This module on one page

- $\chi_s=\chi_0/(1-U\chi_0)$: enhanced spin response.
- $\Sigma=\sum V_{\rm eff}G$ with $U^2(\frac32\chi_s+\frac12\chi_c-\chi_0)$.
- Hot spots: both $\mathbf k$ and $\mathbf k+\mathbf Q$ on the Fermi surface.
- TPSC: effective interactions from sum rules.
- Repulsion peaked at $\mathbf Q$ pairs with a sign change.

| Common mistake | Better |
|---|---|
| Mean-field $T_N$ from $U\chi_0=1$ in 2D | Fluctuations remove it |
| Adding FLEX to second order | Second order is included, count it once |

## Challenge questions

**1.** Why does the factor $\frac32$ in front of $\chi_s$ become $\frac12+1$?

:::answer
Longitudinal fluctuations ($S_z$, no spin flip) come with the bubbles together with charge: $\frac12\chi_s+\frac12\chi_c$. Transverse ones ($S^\pm$, the electron flips its spin) come from particle–hole ladders and give $\chi_s$. By rotation symmetry they are the same function, so the sum is $\frac32\chi_s+\frac12\chi_c$, minus the double-counted second order.
:::

**2.** How would a photoemission experiment detect hot spots?

:::answer
Line widths and mass depend on the angle around the Fermi surface, with maxima where the surface crosses its copy shifted by $\mathbf Q$. In electron-doped cuprates one sees suppressed weight at exactly those points.
:::

## Plan your project: FLEX in two dimensions

Square lattice, 32 × 32, $U=4$, half filling and $n\approx0.85$, $T=0.3\to0.15$. Iterate to self-consistency. Print the Stoner factor $U\chi_0(\mathbf Q)$, $\Sigma$ at node and antinode, and the density of states at the Fermi level estimated from $G(\tau=\beta/2)$.

**Plan before you code.** Reuse the transforms of module 10. Treat $U^2\chi_0$ in $\tau$ directly, and only the rest $V_{\rm eff}-U^2\chi_0$, which falls as $1/\nu^4$, by a frequency sum.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

def flex(U, mu, T, L=32, N=128, M=512, loops=150, fluct=True):
    beta = 1 / T; k = 2 * np.pi * np.arange(L) / L
    xi = -2 * (np.cos(k)[:, None] + np.cos(k)) - mu                  # mu without the Hartree part
    wn = mb.matsubara(beta, N); tau = np.linspace(0, beta, M + 1); h = beta / M
    nm = 2 * np.pi * np.arange(N) / beta
    g0t = -np.exp(-xi[..., None] * tau) / (1 + np.exp(-beta * xi))[..., None]
    E = np.exp(-1j * np.outer(wn, tau)); P = np.exp(1j * np.outer(tau, wn))
    C = np.cos(np.outer(tau, nm))
    x = 1j * wn * h
    a0, b0 = (np.exp(x) - 1 - x) / x**2 * h, (np.exp(-x) - 1 + x) / x**2 * h
    trap = np.full(M + 1, h); trap[[0, -1]] /= 2
    S = np.zeros((L, L, N), complex)
    F, B = (lambda y: np.fft.fft2(y, axes=(0, 1)).real), (lambda y: np.fft.ifft2(y, axes=(0, 1)).real)
    stoner = 0.0
    for it in range(loops):
        G = 1 / (1j * wn - xi[..., None] - S)
        gt = g0t + 2 / beta * ((G - 1 / (1j * wn - xi[..., None])) @ E).real
        gr = B(gt)
        chi_t = gr * gr[..., ::-1]                                    # chi0(r, tau)
        Vt = U**2 * chi_t
        if fluct:
            c0 = F(chi_t * trap) @ C                                  # chi0(q, i nu)
            top = U * c0.max()
            u = U * min(1, 0.98 / top)                                # keep away from the instability while iterating
            rest = u * u * (1.5 * c0 / (1 - u * c0) + 0.5 * c0 / (1 + u * c0) - 2 * c0)
            w = np.full(N, 2.0); w[0] = 1
            Vt = Vt + B((rest * w) @ C.T) / beta
            stoner = top
        st = F(Vt * gr)
        new = (st[..., 1:-1] @ P[1:-1]) * (a0 + b0) + st[..., :1] * a0 + st[..., -1:] * P[-1] * b0
        S = 0.6 * S + 0.4 * new
    n = 2 * (1 + gt[..., 0].mean())
    return wn, S, n, stoner, -beta / np.pi * gt[..., M // 2]

for title, mu in (("half filling", 0.0), ("hole doped", -0.75)):
    print(title)
    print("    T      n    U chi0(max)   Im S(node)  Im S(antinode)   A(node)  A(antinode)   2nd-order Im S(antinode)")
    for T in (0.3, 0.2, 0.15):
        wn, S, n, st, A = flex(4.0, mu, T)
        S2 = flex(4.0, mu, T, fluct=False)[1]
        print(f"  {T:.2f}  {n:.3f}    {st:.3f}       {S[8,8,0].imag:7.3f}      {S[16,0,0].imag:7.3f}        {A[8,8]:.3f}     {A[16,0]:.3f}           {S2[16,0,0].imag:7.3f}")
```

The program prints:

```text
half filling
    T      n    U chi0(max)   Im S(node)  Im S(antinode)   A(node)  A(antinode)   2nd-order Im S(antinode)
  0.30  1.000    0.859        -0.804       -0.881        0.258     0.244            -0.299
  0.20  1.000    0.937        -0.694       -0.812        0.339     0.303            -0.237
  0.15  1.000    0.976        -0.633       -0.765        0.400     0.344            -0.199
hole doped
    T      n    U chi0(max)   Im S(node)  Im S(antinode)   A(node)  A(antinode)   2nd-order Im S(antinode)
  0.30  0.830    0.805        -0.756       -0.807        0.235     0.230            -0.263
  0.20  0.829    0.863        -0.637       -0.714        0.288     0.281            -0.194
  0.15  0.828    0.894        -0.554       -0.646        0.322     0.319            -0.151
```

**Line by line.**

- `chi_t` is a product, as in module 4. Its cosine transform is $\chi_0(\mathbf q,\ii\nu)$, real and positive.
- `rest` is what fluctuations add to second order. In `u` the interaction is limited for the first few iterations, when the non-interacting $\chi_0$ would already be beyond the Stoner instability. At the end the true $U\chi_0$ stays below 1 by itself: self-consistency weakens $\chi_0$.
- On cooling the Stoner product approaches 1, but never reaches it: FLEX respects the absence of order in two dimensions.
- Compare with the last column: spin fluctuations increase the self-energy a lot beyond second order.
- `A` is the spectral weight at the Fermi level averaged over an energy of order $T$. The antinode suffers more than the node.
:::

**Going further.** Linearise the gap equation with $V_{\rm eff}$ and find the temperature where the $d$-wave eigenvalue reaches 1.

## The research frontier

Neutron data combined with photoemission allow a direct test whether spin fluctuations can explain pairing in cuprates and in nickelates such as La₃Ni₂O₇ under pressure. FLEX with many orbitals and first-principles input is a common tool there.

**Read next.** Module 15: what all these approximations have in common.

## Sixteen books, one chapter

:::merge
all: Repeated interactions in the spin channel give an enhanced, slow response that scatters electrons strongly.
mahan 6:14.1; 11:14.2 | uses paramagnons for liquid helium-3.
bruus 14:14.2 | has the RPA response for charge, easily transferred to spin.
coleman 9:14.2; 13:14.1,14.2,14.3 | derives spin fluctuations in itinerant magnets with a path integral.
altland 5:14.2; 6:14.3 | brings in the critical theory of Hertz and Millis.
stefanucci 14:14.1 | has the ladders on the contour, with conserving properties.
martin 15:14.1,14.4; 17:14.3 | compares FLEX and T-matrix with cluster methods.
agd 4:14.2 | shows how spin waves of the Fermi liquid come from the vertex.
fradkin 3:14.2 | follows Stoner's criterion with fluctuations.
differ: χ per spin or total: the instability is Uχ0 = 1 with χ0 per spin, or U χ0/2 = 1 in TPSC papers.
:::

**Further reading on this topic**

:::books
coleman | Chapter 13 | Itinerant magnetism
rohringer | Sections comparing FLEX, parquet and DΓA | Where FLEX stands
:::
