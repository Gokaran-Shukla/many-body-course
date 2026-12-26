---
title: "Screening, RPA and Plasmons"
part: Part II · Self-Energies, One by One
focus: ★★★ Core
time: 8 h
summary: How electrons weaken the forces between them. The polarisation bubble; summing bubbles in the random phase approximation; the Lindhard function in three and two dimensions; static screening and Friedel oscillations; plasmons and the electron–hole continuum; Landau damping; sum rules; the loss function measured by electron spectroscopy; correlation energy; and local field corrections. Project - plasmon dispersion and RPA correlation energy.
tag: The other electrons rearrange, and the bare force becomes W(q, ω).
first: 1,2,3,5
---

Before the next self-energy we need its ingredient: the *screened* interaction $W$. Put a charge into a metal and electrons gather around it within less than an ångström and $10^{-16}$ s. What remains is weak and short-ranged. The price is a dependence on frequency, and a new collective mode, the plasmon.

:::start
plain: Walk through a flock of sheep and it opens around you. From afar one sees you plus the gap: together almost nothing special. An electron with its surrounding hole in the crowd is almost neutral at a distance. If you move too fast, the flock can't follow.
can: compute the Lindhard function and the dielectric function
can: find the plasmon and the region where it decays
can: calculate the correlation energy of the electron gas
words: polarisation, random phase approximation, Lindhard function, dielectric function, plasmon, Thomas–Fermi screening, Friedel oscillations, loss function, f-sum rule, electron–hole continuum
:::

## 11.1 Summing bubbles

| | |
|---|---|
| **Object** | screened interaction $W(\mathbf q,\omega)=V_q/\varepsilon(\mathbf q,\omega)$ |
| **Diagram** | chain of particle–hole bubbles |
| **Formula** | $W=V+V\chi_0V+\dots=\dfrac{V_q}{1-V_q\chi_0(\mathbf q,\omega)}$ |
| **Valid** | small $r_s$ or small $q$; long-range forces |
| **Ingredient** | $\chi_0(\mathbf q,\ii\nu)=\dfrac{2}{V}\sum_k\dfrac{f_k-f_{k+q}}{\ii\nu+\epsilon_k-\epsilon_{k+q}}$ |

:::feyn The screened interaction: the force acts directly, or by polarising the medium once, twice, …
W 0 0 1.8 0
t 2.3 0 =
w 2.8 0 4.4 0
t 4.9 0 +
w 5.3 0 6.5 0
g 6.5 0 7.9 0 0.4
g 7.9 0 6.5 0 0.4
w 7.9 0 9.1 0
t 9.6 0 + …
:::

Each extra bubble brings a factor $V_q\sim1/q^2$. At small $q$ the chain is the most divergent set in each order. Its *sum* is finite.

## 11.2 The Lindhard function

In three dimensions, with $x=q/2k_F$ and static, $\chi_0(q,0)=-2\rho_F\,F(x)$,

$$F(x)=\frac12+\frac{1-x^2}{4x}\ln\left|\frac{1+x}{1-x}\right| .$$

$F(0)=1$, $F(1)=\frac12$, with infinite slope at $q=2k_F$. On the imaginary axis it is smooth and positive, and best for energies.

:::widget lindhard
:::

:::exercise Lindhard on the imaginary axis
In units $k_F=1$, $\hbar^2/m=1$ (so $E_F=\frac12$), with $\rho_F=\frac1{2\pi^2}$ per spin. Write `chi0(q, nu)` as an integral over $k$ of the analytic angular average: $\chi_0(q,\ii\nu)=-\frac{1}{2\pi^2q}\int_0^1k\,\ln\frac{(q^2+2kq)^2+4\nu^2}{(q^2-2kq)^2+4\nu^2}\,\dd k$.

```python starter
import numpy as np

def chi0(q, nu, n=2000):
    return -1 / np.pi**2
```

```python solution
import numpy as np

def chi0(q, nu, n=2000):
    k = (np.arange(n) + 0.5) / n
    a, b = q * q + 2 * k * q, q * q - 2 * k * q
    return -np.mean(k * np.log((a * a + 4 * nu**2) / (b * b + 4 * nu**2))) / (2 * np.pi**2 * q)
```

```python tests
import numpy as np
F = lambda x: 0.5 + (1 - x * x) / (4 * x) * np.log(abs((1 + x) / (1 - x)))
check_close(chi0(0.01, 0.0), -1 / np.pi**2, "small q: the density of states of both spins", tol=1e-3)
check_close(chi0(1.0, 0.0), -F(0.5) / np.pi**2, "static function at q = kF", tol=1e-3)
n = 1 / (3 * np.pi**2)
check_close(chi0(0.05, 2.0) * 4 / 0.0025, -n, "high frequency: -n q^2 / (m nu^2)", tol=2e-3)
```

**Line by line.**

- The third test is the **f-sum rule** at work. It holds for the exact response too: at high frequency electrons react as free particles.
- The logarithm for $\nu=0$ is singular at $k=q/2$, integrable. The midpoint grid avoids the point.
:::

## 11.3 Static screening

For small $q$, $\varepsilon=1+\frac{q_{TF}^2}{q^2}$ with $q_{TF}^2=4\pi e^2\cdot2\rho_F=\frac{4k_F}{\pi a_0}$. The potential of a charge becomes $\frac{Ze}{r}\ee^{-q_{TF}r}$, with a range of about 0.6 Å in copper.

At larger distance the singularity at $2k_F$ takes over: **Friedel oscillations** of the density, $\delta n\sim\frac{\cos2k_Fr}{r^3}$ in three dimensions and $1/r^2$ in two. Scanning tunnelling microscopes see them as ripples around impurities. The RKKY interaction between magnetic atoms is the same function in the spin channel.

In two dimensions $V_q=\frac{2\pi e^2}{q}$ and screening is weaker: a power law $1/r^3$ at large distance instead of an exponential.

:::quiz single
A positive ion in a metal is seen from 5 Å away. Its field is
- [ ] unchanged
- [ ] half as strong
- [x] almost completely hidden, with small ripples
- [ ] reversed
> The screening length is about 0.6 Å. What remains are Friedel oscillations from the sharp Fermi surface.
:::

## 11.4 Plasmons

At $\omega\gg v_Fq$: $\chi_0\approx\frac{nq^2}{m\omega^2}$. Then

$$\varepsilon(q\to0,\omega)=1-\frac{\omega_p^2}{\omega^2},\qquad\omega_p^2=\frac{4\pi ne^2}{m},$$

and $W$ has a pole at $\omega_p$: the whole electron sea swings against the ions. $\hbar\omega_p=\frac{47.1\text{ eV}}{r_s^{3/2}}$: 15.8 eV for aluminium, 5.9 eV for sodium. In two dimensions $\omega_p\propto\sqrt q$ and starts at zero.

The plasmon lives until it enters the **electron–hole continuum**, $\omega<\frac{\hbar q}{m}\left(k_F+\frac q2\right)$, where it decays into single pairs (Landau damping).

:::widget plasmon
:::

:::quiz single
Why does a 5 eV photon not excite the bulk plasmon of aluminium but electrons with 100 keV do?
- [ ] Electrons are heavier
- [x] The plasmon needs about 15 eV, and it's longitudinal, whereas light is transverse
- [ ] Aluminium has no plasmon
- [ ] Photons have no energy
> The probability for an electron to lose energy is proportional to the loss function $-\Im\frac1{\varepsilon(q,\omega)}$, with its peak at $\omega_p$. Light is reflected below $\omega_p$ and passes above it.
:::

:::quiz multi
What happens to the plasmon of a metal when its momentum gets large?
- [x] It enters the electron–hole continuum and decays
- [x] Its energy rises with $q^2$
- [ ] It turns into a photon
- [ ] It becomes massless
> Above a critical momentum near $k_F$ single pairs have the same energy and momentum, and Landau damping sets in.
:::

## 11.5 Correlation energy

The energy gained by dynamic screening, by integrating over the coupling constant:

$$E_c^{RPA}=\frac{1}{2}\int\frac{\dd^3q}{(2\pi)^3}\int\frac{\dd\nu}{2\pi}\Big[\ln\big(1-V_q\chi_0(q,\ii\nu)\big)+V_q\chi_0(q,\ii\nu)\Big].$$

For small $r_s$: $E_c/N=0.0622\ln r_s-0.142$ Ry from rings, and $+0.046$ from second-order exchange. RPA is about 30 % too large at metallic densities. Its error is nearly constant, so *differences* between solids are good, and it includes van der Waals forces. Hence the use of RPA total energies in solid-state codes.

:::exercise Plasmon frequency
Write `plasmon(q, rs)` in units $k_F=1,\hbar^2/m=1$, using the high-frequency expansion $\chi_0\approx\frac{nq^2}{\omega^2}\left(1+\frac{3q^2}{5\omega^2}\right)$ and $V_q=\frac{4\pi\alpha r_s}{q^2}$, $\alpha=0.5211$, $n=\frac1{3\pi^2}$. Solve $1=V_q\chi_0$ for $\omega$ (a quadratic in $\omega^2$).

```python starter
import numpy as np

def plasmon(q, rs):
    return 1.0
```

```python solution
import numpy as np

def plasmon(q, rs):
    wp2 = 4 * np.pi * 0.5211 * rs / (3 * np.pi**2)
    return np.sqrt((wp2 + np.sqrt(wp2**2 + 4 * wp2 * 0.6 * q * q)) / 2)
```

```python tests
import numpy as np
EF = 50.1 / 3.93**2                                    # eV, sodium
check_close(plasmon(1e-6, 3.93) * 2 * EF, 47.1 / 3.93**1.5, "sodium: 6.0 eV", tol=0.05)
w0, w1 = plasmon(0, 2.0), plasmon(0.05, 2.0)
check_close((w1**2 - w0**2) / 0.0025, 0.6, "dispersion: w^2 = wp^2 + (3/5) vF^2 q^2", tol=0.02)
```

**Line by line.**

- `EF = 50.1/rs^2` eV converts to physical units: one unit of energy is $2E_F$.
- $\frac35v_F^2$ is the mean of $v_x^2$ times three: the pressure of the Fermi gas acts as a restoring force.
:::

## 11.6 Beyond RPA

RPA forgets that electrons with parallel spin already keep apart, and that opposite spins avoid each other at short distance. The usual repair is a **local field factor** $f_{xc}(q)$: $\chi=\frac{\chi_0}{1-(V_q+f_{xc})\chi_0}$, known from quantum Monte Carlo and used in time-dependent density-functional theory. In solids $\varepsilon$ is a matrix in reciprocal lattice vectors, and bound electron–hole pairs (excitons) need ladder diagrams (module 15).

In models with few bands one goes the other way: *exclude* the bubbles inside the model bands and get the interaction $U(\omega)$ of the model (**constrained RPA**).

:::quiz multi
In constrained RPA for a $d$-band model, which bubbles are summed into $U$?
- [x] Transitions from filled ligand bands to empty $d$ states
- [x] Transitions from $d$ states to higher empty bands
- [ ] $d$–$d$ transitions
- [x] Ligand to higher empty bands
> The model will treat $d$–$d$ screening itself. Including it in $U$ would count it twice. Typical result: the bare 20 eV are reduced to 2 to 4 eV.
:::

## This module on one page

- $W=V/(1-V\chi_0)$: chain of bubbles.
- Static: $q_{TF}$, exponential screening, Friedel oscillations at $2k_F$.
- Dynamic: plasmon $\omega_p^2=4\pi ne^2/m$, damped in the electron–hole continuum.
- $-\Im(1/\varepsilon)$ is what energy-loss spectroscopy measures. The f-sum rule fixes the high frequencies.
- RPA energies: good for long-range correlation.

| Common mistake | Better |
|---|---|
| Static screening for fast processes | At $\omega>\omega_p$ nothing screens |
| Factor 2 for spin in $\chi_0$ | $\chi_0(0)=-2\rho_F$ per spin density $\rho_F$ |

## Challenge questions

**1.** Show that RPA fulfils the f-sum rule.

:::answer
At high frequency $\chi=\frac{\chi_0}{1-V\chi_0}\to\chi_0$, because $\chi_0\sim1/\omega^2$. The coefficient $\frac{nq^2}{m}$ is the first moment of $-\Im\chi/\pi$ (times 2). So RPA keeps it exactly. This is because RPA is a conserving approximation.
:::

**2.** Graphite's plasmon at 7 eV and that at 27 eV: where do they come from?

:::answer
The $\pi$ electrons (one per atom) and all four valence electrons ($\pi+\sigma$). Interband transitions shift them from the free-electron values. $\varepsilon$ crosses zero twice.
:::

## Plan your project: plasmons and correlation energy

(a) From the exact Lindhard function on the real axis find the plasmon energy for $r_s=2$ and 4 as a function of $q$ and the momentum $q_c$ at which it enters the continuum. (b) Integrate the RPA correlation energy and compare with published RPA and quantum Monte Carlo values.

**Plan before you code.** (a) For $\omega$ above the continuum $\chi_0$ is real: replace $\ii\nu\to\omega$ in the logarithm: $\ln\frac{(q^2+2kq)^2-4\omega^2}{(q^2-2kq)^2-4\omega^2}$. (b) Gauss–Legendre in $q$ and $\nu$, with $\nu=q\,u$ to follow the natural scale.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

al = (4 / (9 * np.pi)) ** (1 / 3)                         # alpha = 0.5211;  1/kF = alpha rs a0
x, wx = np.polynomial.legendre.leggauss(120)
k, wk = (x + 1) / 2, wx / 2                               # k from 0 to kF = 1

def chi_real(q, w):                                       # above the continuum
    a, b = q * q + 2 * k * q, q * q - 2 * k * q
    return -np.sum(wk * k * np.log(abs((a * a - 4 * w * w) / (b * b - 4 * w * w)))) / (2 * np.pi**2 * q)

def plasmon(q, rs):
    V = 4 * np.pi * al * rs / q**2
    edge = q + q * q / 2
    lo, hi = edge * (1 + 1e-9), 5.0
    f = lambda w: 1 - V * chi_real(q, w)
    if f(lo) > 0: return None                             # no zero above the continuum: Landau damped
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) < 0 else (lo, m)
    return lo

for rs in (2.0, 4.0):
    EF = 50.1 / rs**2
    print(f"rs = {rs}:  classical plasma frequency {47.1/rs**1.5:.2f} eV")
    print("   q/kF   plasmon (eV)   top of the electron-hole continuum (eV)")
    for q in (0.05, 0.3, 0.6, 0.8, 1.0):
        w = plasmon(q, rs)
        print(f"   {q:4.2f}   {'damped' if w is None else f'{w*2*EF:6.2f}':>8s}       {(q+q*q/2)*2*EF:6.2f}")
    q = np.linspace(0.3, 1.5, 241)
    print(f"   enters the continuum at q_c = {next(v for v in q if plasmon(v, rs) is None):.2f} kF")

def ec(rs):                                               # RPA correlation energy, Ry per electron
    y, wy = np.polynomial.legendre.leggauss(60)
    q = (1 + y) / (1 - y) ; jq = 2 / (1 - y) ** 2         # q from 0 to infinity
    u = q                                                 # same map for nu = q u
    tot = 0.0
    for qi, wi in zip(q, wy * jq):
        nu = qi * u * (1 + qi / 2)
        a, b = qi * qi + 2 * k * qi, qi * qi - 2 * k * qi
        c0 = -(wk * k * np.log((a * a + 4 * nu[:, None] ** 2) / (b * b + 4 * nu[:, None] ** 2))).sum(1) / (2 * np.pi**2 * qi)
        X = -4 * np.pi * al * rs / qi**2 * c0
        tot += wi * qi**2 / (2 * np.pi**2) * np.sum(wy * jq * qi * (1 + qi / 2) * (np.log1p(X) - X)) / np.pi
    e = 0.5 * tot * 3 * np.pi**2                          # divide by n = 1/(3 pi^2); energy unit = 2 E_F
    return e * 2 / (al * rs) ** 2                         # 2 E_F = 2/(alpha rs)^2 Ry

print("\n rs    RPA (this program)   published RPA    quantum Monte Carlo   (Ry per electron)")
for rs, r, q in ((1, -0.1578, -0.119), (2, -0.1236, -0.090), (4, -0.0936, -0.064), (5, -0.0850, -0.056)):
    print(f"{rs:3d}      {ec(float(rs)):8.4f}            {r:8.4f}          {q:7.3f}")
```

The program prints:

```text
rs = 2.0:  classical plasma frequency 16.65 eV
   q/kF   plasmon (eV)   top of the electron-hole continuum (eV)
   0.05      16.69         1.28
   0.30      17.71         8.64
   0.60      21.52        19.54
   0.80     damped        28.06
   1.00     damped        37.58
   enters the continuum at q_c = 0.73 kF
rs = 4.0:  classical plasma frequency 5.89 eV
   q/kF   plasmon (eV)   top of the electron-hole continuum (eV)
   0.05       5.90         0.32
   0.30       6.08         2.16
   0.60       6.73         4.88
   0.80       7.62         7.01
   1.00     damped         9.39
   enters the continuum at q_c = 0.95 kF

 rs    RPA (this program)   published RPA    quantum Monte Carlo   (Ry per electron)
  1       -0.1576             -0.1578           -0.119
  2       -0.1236             -0.1236           -0.090
  4       -0.0936             -0.0936           -0.064
  5       -0.0849             -0.0850           -0.056
```

**Line by line.**

- `edge` is the largest energy of a single particle–hole pair at momentum $q$. Above it $\chi_0$ is real, and the zero of $\varepsilon$ is an undamped plasmon.
- At small $q$ the classical value comes out. The energy rises with $q$ until the plasmon meets the continuum at $q_c$.
- The map $q=\frac{1+y}{1-y}$ covers $0\ldots\infty$ with 60 points. Scaling $\nu$ with $q$ puts the points where the integrand lives.
- The program reproduces the published RPA energies. Compared with quantum Monte Carlo they are about 30 to 50 % too large, mostly at short distance, where RPA lets electrons come too close.
:::

**Going further.** Add the Hubbard local field factor $f=-V_q\frac{q^2}{2(q^2+k_F^2)}$ and see how much of the error disappears.

## The research frontier

Plasmons in graphene and in two-dimensional superlattices are tuned by gates and imaged in real space. Momentum-resolved energy-loss experiments report strange, featureless charge response in cuprates that no RPA can explain.

**Read next.** Module 12: the self-energy made with $W$.

## Sixteen books, one chapter

:::merge
all: Chains of bubbles turn the bare force into W = V/(1 − Vχ0), with screening at low and plasmons at high frequency.
mattuck 10:11.1; 12:11.5; 13:11.2,11.4 | derives RPA by pictures, and plasmons from the two-particle propagator.
fetter 4:11.1,11.5; 5:11.2,11.3,11.4; 8:11.3; 9:11.4 | has the most complete account, for zero and finite temperature.
mahan 5:11.1,11.2,11.4,11.5,11.6 | lists all approximations for the dielectric function, with local field corrections.
agd 6:11.1 | treats electromagnetic response of absorbing media and van der Waals forces.
bruus 6:11.1,11.3; 14:11.1,11.2,11.4,11.5 | is clear on RPA in both the diagram and equation-of-motion form.
coleman 7:11.2,11.5; 9:11.4 | includes the large-N argument for RPA.
altland 4:11.5; 5:11.1,11.4 | derives RPA from a Hubbard–Stratonovich field.
stefanucci 13:11.4; 15:11.2,11.4,11.5 | adds the real-time build-up of screening.
martin 11:11.1; 14:11.1,11.6 | connects with optical spectra and constrained RPA.
pines 3:11.3; 4:11.2,11.4; 5:11.1,11.5 | explains screening and plasmons with sum rules. The clearest physical account.
kadanoff 7:11.1 | derives RPA as time-dependent Hartree theory.
differ: χ0 (density response) and polarisation P or Π differ in sign and in units of V.
:::

**Further reading on this topic**

:::books
mahan | Chapter 5 | The electron gas in depth
fetter | Chapter 5 | Linear response and collective modes
:::
