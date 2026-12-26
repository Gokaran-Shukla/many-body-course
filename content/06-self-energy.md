---
title: "Dyson's Equation and the Self-Energy"
part: Part I · The Tools
focus: ★★★ Core
time: 8 h
summary: The central object of the course. Reducible and irreducible diagrams; Dyson's equation; what real and imaginary parts mean; quasiparticle energy, weight, mass and lifetime; analytic properties and Kramers–Kronig; high-frequency expansion and exact moments; static and dynamic parts; how to extract the self-energy from exact or measured data; self-consistency; and six tests every self-energy must pass. Project - the exact self-energy of a cluster and a complete health check.
tag: What Σ is, what each part of it means, and how to check that yours is right.
first: 1,2,3,6
---

Now the hero enters. This module collects everything that is true of *any* self-energy, whatever its origin. The rest of the course fills in particular cases. Come back here whenever you have calculated one: the six tests of section 6.6 catch most errors.

:::start
plain: Suppose your walk to work takes longer than the distance suggests. The extra time has two parts. Some is steady, like a slope. Some depends on chance meetings. The self-energy is this bill of extras for an electron: a shift of its energy and a limit to its lifetime.
can: derive Dyson's equation and use it
can: turn a self-energy into quasiparticle numbers
can: test any self-energy for physical sense
words: self-energy, Dyson's equation, irreducible diagram, quasiparticle weight, effective mass, lifetime, Kramers–Kronig relations, moment expansion, self-consistency
:::

## 6.1 Irreducible diagrams

Take any diagram for $G$. Either it falls into two parts when one inner electron line is cut (**reducible**), or not. Collect all irreducible pieces without their outer legs and call the sum $\Sigma$. Every diagram is then a chain of such pieces:

:::feyn Dyson's equation: chains of irreducible parts
G 0 0 1.4 0
t 1.8 0 =
g 2.2 0 3.6 0
t 4 0 +
g 4.4 0 5.4 0
o 5.9 0 0.5 Σ
g 6.4 0 7.4 0
t 7.8 0 +
g 8.2 0 9 0
o 9.5 0 0.5 Σ
g 10 0 10.8 0
o 11.3 0 0.5 Σ
g 11.8 0 12.6 0
t 13.1 0 + …
:::

$$G=G_0+G_0\Sigma G\quad\Longleftrightarrow\quad\boxed{\;G^{-1}=G_0^{-1}-\Sigma,\qquad G(\mathbf k,\omega)=\frac1{\omega-\xi_{\mathbf k}-\Sigma(\mathbf k,\omega)}\;}$$

A *finite* number of diagrams for $\Sigma$ gives *infinitely* many for $G$. This is essential. A finite sum for $G$ has higher and higher poles at $\xi_k$ and can never shift a peak. For several orbitals, sites or spins all quantities are matrices.

:::quiz single
You add the first three diagrams of $G$ but don't use Dyson's equation. What can such a sum never do?
- [ ] Depend on temperature
- [ ] Have an imaginary part
- [x] Move a pole to a new energy
- [ ] Conserve spin
> Each term has poles only at the old energy, of higher and higher order. A shift needs the infinite geometric series.
:::

## 6.2 What the parts mean

Near a peak at $E_k=\xi_k+\Re\Sigma(k,E_k)$ expand in $\omega-E_k$:

$$G(k,\omega)\approx\frac{Z_k}{\omega-E_k+\ii\Gamma_k/2}+\text{background},$$

$$Z_k=\left[1-\frac{\partial\Re\Sigma}{\partial\omega}\right]^{-1}_{E_k},\qquad\Gamma_k=-2Z_k\,\Im\Sigma(k,E_k),\qquad\frac{m}{m^*}=Z\left[1+\frac{\partial\Re\Sigma/\partial k}{\partial\epsilon/\partial k}\right].$$

| Part of $\Sigma$ | Effect |
|---|---|
| constant real part | shift of the level |
| $k$-dependence of the real part | changed velocity (Fock) |
| $\omega$-dependence of the real part | reduced weight $Z$, heavier mass |
| imaginary part | finite lifetime $1/\Gamma$ |
| pole in $\Sigma$ near $\omega=0$ | gap: Mott, superconductor, density wave |

A peak is a **quasiparticle** only if $\Gamma_k\ll|E_k|$. Otherwise the word has no meaning.

:::widget spectral
:::

:::exercise Quasiparticle numbers
Write `quasiparticle(w, S, xi)` for complex arrays $\Sigma(\omega)$ on the grid `w`. Find the solution $E$ of $\omega-\xi-\Re\Sigma=0$ closest to zero (by sign change and linear interpolation), then return `(E, Z, Gamma)`.

```python starter
import numpy as np

def quasiparticle(w, S, xi):
    E = xi + np.interp(xi, w, S.real)
    return E, 1.0, -2 * np.interp(E, w, S.imag)
```

```python solution
import numpy as np

def quasiparticle(w, S, xi):
    f = w - xi - S.real
    i = np.where(np.sign(f[1:]) * np.sign(f[:-1]) <= 0)[0]
    roots = w[i] - f[i] * (w[i + 1] - w[i]) / (f[i + 1] - f[i])
    E = roots[np.argmin(abs(roots))]
    Z = 1 / (1 - np.interp(E, w, np.gradient(S.real, w)))
    return E, Z, -2 * Z * np.interp(E, w, S.imag)
```

```python tests
import numpy as np
w = np.linspace(-3, 3, 60001)
S = -1.0 * w - 0.2j * w**2
check_close(quasiparticle(w, S, 0.4), (0.2, 0.5, 2 * 0.5 * 0.2 * 0.04), "a simple Fermi liquid", tol=1e-6)
S = 0.09 / (w + 1.0 + 0.05j)
E, Z, G = quasiparticle(w, S, 0.3)
check_close(E - 0.3 - (0.09 / (E + 1 + 0.05j)).real, 0, "solves the implicit equation", tol=1e-6)
check(0.9 < Z < 0.96, "a distant boson takes a little weight")
```

**Line by line.**

- The equation for $E$ is implicit: $\Sigma$ must be taken at $E$, not at $\xi$. The first-order version, $E\approx\xi+Z\Re\Sigma(\xi)$, is used in GW codes.
- Several roots can exist. The one nearest the Fermi level is the quasiparticle, others may be satellites or false crossings where $\Im\Sigma$ is large.
:::

## 6.3 Analytic structure

$\Sigma(z)$ inherits the structure of $G$ (compare the embedding formula of module 2):

$$\Sigma(\mathbf k,z)=\Sigma^\infty(\mathbf k)+\int\frac{s_{\mathbf k}(x)}{z-x}\,\dd x,\qquad s_{\mathbf k}(x)=-\frac1\pi\Im\Sigma^R(\mathbf k,x)\ge0 .$$

- Static part $\Sigma^\infty$: Hartree–Fock with the *exact* density matrix.
- Dynamic part: positive weight $s(x)$. So real and imaginary part are tied by **Kramers–Kronig**: $\Re\Sigma(\omega)=\Sigma^\infty+\frac1\pi P\!\int\frac{\Im\Sigma(x)}{x-\omega}\dd x$.

Calculate the imaginary part (usually a golden-rule integral), and the real part follows.

:::exercise Kramers–Kronig on a grid
Write `real_from_imag(w, im)` with the Maclaurin rule: $\Re\Sigma(\omega_i)=\frac{2h}\pi\sum_{j-i\text{ odd}}\frac{\Im\Sigma_j}{\omega_j-\omega_i}$. It avoids the singular point.

```python starter
import numpy as np

def real_from_imag(w, im):
    h = w[1] - w[0]
    return np.array([h / np.pi * np.sum(np.delete(im, i) / (np.delete(w, i) - w[i])) for i in range(len(w))]) * 0
```

```python solution
import numpy as np

def real_from_imag(w, im):
    h, out = w[1] - w[0], np.empty(len(w))
    for i in range(len(w)):
        j = np.arange((i + 1) % 2, len(w), 2)
        out[i] = 2 * h / np.pi * np.sum(im[j] / (w[j] - w[i]))
    return out
```

```python tests
import numpy as np
w = np.linspace(-60, 60, 6001)
S = 0.5 / (w - 0.7 + 0.3j)
r = real_from_imag(w, S.imag)
m = abs(w) < 10
check(np.max(abs(r - S.real)[m]) < 5e-3, "one broadened pole")
```

**Line by line.**

- Taking only points at odd distance is as if the singular point was skipped symmetrically, with twice the weight for the others. The error is that of the trapezoid rule for a smooth function.
- The remaining error comes from the cut at $\pm60$: the tail of $\Im\Sigma$ outside.
:::

:::quiz single
Someone reports $\Re\Sigma(\omega)$ with a strong dip at 50 meV and $\Im\Sigma=0$ from 0 to 1 eV. Your reaction?
- [ ] Fine, phonons do that
- [x] Impossible: structure in the real part needs an imaginary part nearby
- [ ] Fine at $T=0$
- [ ] The sign must be wrong
> Real and imaginary parts determine each other by Kramers–Kronig relations.
:::

## 6.4 High frequencies

Expand for large $z$: $\Sigma=\Sigma^\infty+\frac{\Sigma_1}{z}+\cdots$. The coefficients are equal-time averages. For the Hubbard model

$$\Sigma_\sigma^\infty=U\langle n_{\bar\sigma}\rangle,\qquad\Sigma_{1\sigma}=U^2\langle n_{\bar\sigma}\rangle\left(1-\langle n_{\bar\sigma}\rangle\right),$$

*exactly*, for any lattice and temperature. So the area under $-\Im\Sigma/\pi$ is fixed: $\frac{U^2}4$ at half filling. If $\Im\Sigma$ becomes small near the Fermi level, the weight must be elsewhere. For the Coulomb gas $\Sigma_1$ has a similar form with the pair correlation function.

:::quiz multi
For the Hubbard model at half filling the area of $-\Im\Sigma/\pi$ is $U^2/4$ exactly. What follows?
- [x] An approximation with another area can't be exact
- [x] If $\Im\Sigma$ is small near $E_F$, it must be large elsewhere
- [ ] $\Im\Sigma$ is the same at all $\mathbf k$
- [ ] The system is an insulator
> The area is fixed at each $\mathbf k$ and temperature, but its distribution isn't.
:::

## 6.5 Going backwards

From an exact or measured $G$: $\Sigma=G_0^{-1}-G^{-1}$. In matrices for many orbitals. This is the way to learn what the true self-energy looks like. In ARPES one uses the same relation: peak position against bare band gives $\Re\Sigma$, width gives $\Im\Sigma$, and Kramers–Kronig between them is a test for the assumed bare band.

A useful set of exact cases, all at half filling and measured from the Hartree energy:

| System | $\Sigma(\omega)$ |
|---|---|
| Hubbard atom, any $T$ | $U^2/4\omega$ |
| Hubbard dimer, bonding/antibonding, $T=0$ | $\frac{U^2/4}{\omega\mp3t}$ |
| level in a bath | $V^2g(\omega)$ |

## 6.6 Six tests

1. **Causality**: $\Im\Sigma^R\le0$ everywhere. (Truncated vertex corrections often fail here.)
2. **Kramers–Kronig** between the parts.
3. **Tail**: $\Sigma^\infty$ and $\Sigma_1$ have the exact values, or the approximation's own.
4. **Sum rule**: $\int A\,\dd\omega=1$ after Dyson.
5. **Conservation**: the density from $G$ equals the one you want, and Luttinger's count holds where it applies (module 19).
6. **Limits**: weak coupling, atomic limit, high temperature.

And one warning on **self-consistency**. Using the dressed $G$ inside $\Sigma[G]$ includes more diagrams and guarantees conservation laws if $\Sigma$ comes from a functional (module 15). It doesn't guarantee better spectra: errors that cancel in a one-shot calculation may no longer do so.

:::quiz multi
Which self-energies can't be right?
- [x] $\Im\Sigma^R(\omega)>0$ in some range
- [ ] $\Im\Sigma^R(\omega)=0$ at $\omega=0$ and $T=0$
- [x] $\Sigma(\omega)=a\,\omega$ for all $\omega$, with $a<0$
- [x] $\Re\Sigma$ depends on frequency while $\Im\Sigma=0$ everywhere
> The second is a Fermi liquid. The third has no finite tail and violates $\Sigma\to$ const. The last contradicts Kramers–Kronig: any frequency dependence needs an imaginary part somewhere.
:::

## This module on one page

- $\Sigma$: all diagrams that survive cutting one line. $G^{-1}=G_0^{-1}-\Sigma$.
- Real part shifts, its slope takes weight, imaginary part damps, a pole opens a gap.
- $\Sigma=\Sigma^\infty+\int s(x)/(z-x)$, $s\ge0$.
- Hubbard tails: $Un$ and $U^2n(1-n)$.
- Six tests: causality, Kramers–Kronig, tail, sum rule, conservation, limits.

| Common mistake | Better |
|---|---|
| Evaluating $\Sigma$ at the bare energy | Solve $E=\xi+\Re\Sigma(E)$ |
| $\Gamma=-2\Im\Sigma$ | Times $Z$ |
| "Self-consistent is always better" | Better thermodynamics, not always spectra |

## Challenge questions

**1.** Show that $0<Z\le1$ at a quasiparticle pole.

:::answer
$-\partial\Re\Sigma/\partial\omega=\int\frac{s(x)}{(\omega-x)^2}\dd x\ge0$ where $s(\omega)=0$. So the bracket in $Z^{-1}$ is at least 1. The missing weight $1-Z$ equals the area of the background.
:::

**2.** Two electrons with the same bare energy have self-energies that differ by a constant. Can a photoemission experiment at one energy tell bare energy and static self-energy apart?

:::answer
No. Only $\xi+\Sigma^\infty$ appears in $G$. The split between "band structure" and "self-energy" is a matter of definition. This is behind the double-counting problem of DFT + DMFT (module 21): what part of the static self-energy does the density functional already contain?
:::

## Plan your project: an exact self-energy and its health check

Take the Hubbard ring with 4 sites. Compute $G(k,z)$ by full diagonalisation of all 256 states at finite temperature, extract $\Sigma(k,z)$, and run the six tests. Look at $k=\pi/2$, which sits on the Fermi surface.

**Plan before you code.** Use `mb.hubbard` and `mb.lehmann` with $c_k$. Tests: sign of $\Im\Sigma$ at $\omega+\ii\eta$, tail at large $z$, area.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

L, U, beta = 4, 4.0, 5.0
hop = np.zeros((L, L))
for i in range(L):
    hop[i, (i + 1) % L] = hop[(i + 1) % L, i] = -1.0
H, c = mb.hubbard(hop, U, U / 2)                       # half filling: mu = U/2
ks = 2 * np.pi * np.arange(3) / L                      # 0, pi/2, pi

def ck(k):
    return sum(np.exp(-1j * k * j) * c[j] for j in range(L)) / np.sqrt(L)

def G(k, z):
    A = ck(k)
    return mb.lehmann(H, A, A.conj().T, z, beta)

def Sigma(k, z):                                        # measured from the Hartree energy U/2
    return np.asarray(z) + 2 * np.cos(k) - 1 / G(k, z)

w = np.linspace(-20, 20, 4001) + 0.1j
print("  k/pi    max Im Sigma    area of -Im Sigma/pi   tail z*Sigma at 500i    area of A     (exact U^2/4 =", U * U / 4, ")")
for k in ks:
    S = Sigma(k, w); A = -G(k, w).imag / np.pi
    print(f"  {k/np.pi:4.1f}   {S.imag.max():11.2e}   {np.sum(-S.imag)/np.pi*0.01:18.4f}   {(500j*Sigma(k, 500j)).real:18.4f}   {np.sum(A)*0.01:14.4f}")

S = Sigma(np.pi / 2, w)
r = mb.kk_real(w.real, S.imag)
m = abs(w.real) < 6
print(f"Kramers-Kronig, largest deviation: {np.max(abs(r - S.real)[m]):.3f} (largest |Re Sigma| {np.max(abs(S.real)):.2f})")

wn = mb.matsubara(beta, 3)
print("\nIm Sigma(i w_n):    n = 0      1      2      behaviour")
for k in ks:
    s = Sigma(k, 1j * wn).imag
    print(f"  k = {k/np.pi:.1f} pi      " + " ".join(f"{x:7.3f}" for x in s) + ("     grows towards zero: insulating" if s[0] < s[1] else "     shrinks towards zero"))
print("second order for the atom at n = 0:", round(-U**2 / 4 / wn[0], 3))
```

The program prints:

```text
  k/pi    max Im Sigma    area of -Im Sigma/pi   tail z*Sigma at 500i    area of A     (exact U^2/4 = 4.0 )
   0.0     -8.04e-04               3.9868               3.9998           0.9968
   0.5     -1.10e-03               3.9869               3.9998           0.9968
   1.0     -8.04e-04               3.9868               3.9998           0.9968
Kramers-Kronig, largest deviation: 0.000 (largest |Re Sigma| 7.86)

Im Sigma(i w_n):    n = 0      1      2      behaviour
  k = 0.0 pi       -0.326  -0.593  -0.624     shrinks towards zero
  k = 0.5 pi       -2.720  -1.105  -0.799     grows towards zero: insulating
  k = 1.0 pi       -0.326  -0.593  -0.624     shrinks towards zero
second order for the atom at n = 0: -6.366
```

**Line by line.**

- `Sigma` inverts Dyson's equation. It is exact within the finite cluster.
- Test 1: $\Im\Sigma$ never becomes positive. Tests 3 and 4: area and tail equal $U^2/4=4$, and $A$ integrates to 1 (up to the tails outside the window).
- Kramers–Kronig holds within the accuracy of the window and the grid.
- On the Matsubara axis one sees the physics at a glance. At $k=\pi/2$, on the Fermi surface, $|\Im\Sigma|$ grows as the frequency falls: a pole at $\omega=0$, the mark of an insulator. Away from it, the behaviour is milder.
- The value at the lowest frequency for $k=\pi/2$ is less than half of the atomic $U^2/4\omega$: hopping lets the electrons get out of each other's way.
:::

**Going further.** Move $\mu$ away from half filling and watch the tail follow $U^2n(1-n)$.

## The research frontier

Extracting self-energies from experiment is an active field: machine-learned inversion of ARPES maps without assuming a bare band, and "quasiparticle interference" seen by tunnelling microscopes. On the theory side the search for approximations that keep causality *and* include vertex corrections continues.

**Read next.** Part II begins with the only case that is exact: leads and baths.

## Sixteen books, one chapter

:::merge
all: Chains of irreducible parts sum to Dyson's equation, and Σ(k, ω) holds shift, weight and lifetime.
mattuck 8:6.2; 10:6.1,6.2; 11:6.6 | sums the chains with pictures and discusses self-consistent renormalisation at length.
fetter 3:6.1,6.2; 9:6.3 | derives Dyson's equation and the analytic properties at zero and finite temperature.
agd 2:6.1,6.3 | gives the irreducible parts, then the vertex part, on a few pages.
mahan 2:6.1; 3:6.1,6.3 | states the rules for retarded functions, as needed in calculations.
bruus 13:6.1,6.2 | is clear on irreducibility.
coleman 7:6.1,6.2; 8:6.2 | explains the physical meaning well.
altland 4:6.1 | shows the same structure in the field integral.
stefanucci 6:6.2; 9:6.6; 10:6.1,6.3,6.4 | has a full chapter with exact results on self-energy and screened interaction.
martin 7:6.2; 8:6.4; 9:6.6; 10:6.5 | discusses quasiparticles, tails and self-consistency with a view to codes.
economou 11:6.2; 12:6.1 | connects with the resolvent of the one-particle case.
differ: "Proper" (Fetter, Mattuck) and "irreducible" (most others) mean the same. Σ sometimes includes the chemical potential or the Hartree term, sometimes not.
:::

**Further reading on this topic**

:::books
mattuck | Chapters 8, 10 and 11 | The physical picture
stefanucci | Chapter 10 | All exact statements
:::
