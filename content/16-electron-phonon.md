---
title: "Electrons and Phonons"
part: Part III · Electrons and Bosons
focus: ★★★ Core
time: 8 h
summary: The self-energy from lattice vibrations. Coupling constants and the Fan–Migdal diagram; Migdal's theorem; the Eliashberg function; mass enhancement and kinks; line widths against temperature; the static Debye–Waller term and the temperature dependence of band gaps; polar coupling; self-energy of the phonon itself; and extraction from photoemission. Project - a kink made and analysed.
tag: Scenario 8. The electron drags the lattice, and near the Fermi level it gets heavier.
first: 1,2,3,4
---

An electron attracts the ions around it, the lattice relaxes, and the electron moves with this deformation. In diagram language it emits a phonon and absorbs it again. This is the best understood self-energy in solids: a small parameter makes the lowest diagram nearly exact.

:::start
plain: Walk on a soft mattress and it sinks under you. You carry a dent with you, and you feel heavier. Run very fast and the mattress has no time to sink: you feel light again. The change between the two happens at the speed at which the mattress can respond.
can: compute the self-energy from an Eliashberg function
can: read λ from a kink
can: explain why gaps shrink with temperature
words: electron–phonon coupling, Fan–Migdal self-energy, Migdal's theorem, Eliashberg function, mass enhancement, kink, Debye–Waller term, phonon softening
:::

## 16.1 The recipe

| | |
|---|---|
| **Scenario** | $H_{ep}=\frac{1}{\sqrt N}\sum g_{\mathbf{kq}}\,c^\dagger_{\mathbf k+\mathbf q}c_{\mathbf k}(b_{\mathbf q}+b^\dagger_{-\mathbf q})$ |
| **Diagram** | electron line with one phonon arc |
| **Self-energy** | $\Sigma_{\mathbf k}(\omega)=\dfrac1N\sum_{\mathbf q}\lvert g\rvert^2\left[\dfrac{b_{\mathbf q}+1-f_{\mathbf k+\mathbf q}}{\omega-\xi_{\mathbf k+\mathbf q}-\omega_{\mathbf q}+\ii0^+}+\dfrac{b_{\mathbf q}+f_{\mathbf k+\mathbf q}}{\omega-\xi_{\mathbf k+\mathbf q}+\omega_{\mathbf q}+\ii0^+}\right]$ |
| **Valid** | $\hbar\omega_D/E_F\ll1$ (Migdal), any reasonable $\lambda$ below lattice instability |
| **Lacks** | polaron formation, narrow bands |

:::feyn The Fan–Migdal self-energy, and the static Debye–Waller term
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
p 1 1 4 1 0.7
g 7 1.4 8.2 1.4
. 8.2 1.4
g 8.2 1.4 9.4 1.4
p 8.2 1.4 8.2 1.4 0.5
:::

First term: emission (possible even at $T=0$, if the final state is empty). Second: absorption of a thermal phonon, or filling of a hole. The **vibrations also move with $u^2$**: the second-order change of the lattice potential gives the static Debye–Waller diagram.

**Migdal's theorem**: a vertex correction costs a factor $\lambda\frac{\hbar\omega_D}{E_F}\sim10^{-2}$, because electrons are much faster than ions. So one diagram with full $G$ suffices.

## 16.2 The Eliashberg function

For metals only the average over the Fermi surface counts:

$$\alpha^2F(\Omega)=\rho_F\langle\langle|g|^2\delta(\Omega-\omega_{\mathbf q})\rangle\rangle_{FS},\qquad\lambda=2\int_0^\infty\frac{\alpha^2F(\Omega)}{\Omega}\dd\Omega .$$

With a wide band

$$-\Im\Sigma(\omega,T)=\pi\int_0^\infty\dd\Omega\,\alpha^2F(\Omega)\,\left[2b(\Omega)+f(\Omega+\omega)+f(\Omega-\omega)\right].$$

- $T=0$: $-\Im\Sigma=\pi\int_0^{|\omega|}\alpha^2F$: it rises until $|\omega|$ exceeds the highest phonon and then stays constant. Below the lowest phonon no decay is possible.
- High $T$: $-2\Im\Sigma=2\pi\lambda k_BT$. **Line widths at high temperature measure λ.**

:::exercise Width from an Eliashberg function
Write `im_sigma(w, T, Om, a2F)` for arrays `Om`, `a2F` and a list of energies.

```python starter
import numpy as np

def im_sigma(w, T, Om, a2F):
    h = Om[1] - Om[0]
    return np.array([-np.pi * h * np.sum(a2F[Om < abs(x)]) for x in np.atleast_1d(w)])
```

```python solution
import numpy as np

def im_sigma(w, T, Om, a2F):
    h = Om[1] - Om[0]
    f = lambda x: 0.5 * (1 - np.tanh(x / 2 / T))
    b = 1 / np.expm1(Om / T)
    return np.array([-np.pi * h * np.sum(a2F * (2 * b + f(Om + x) + f(Om - x))) for x in np.atleast_1d(w)])
```

```python tests
import numpy as np
Om = (np.arange(2000) + 0.5) * 30e-3 / 2000             # Debye spectrum up to 30 meV
lam = 0.8
a2F = lam * (Om / 30e-3) ** 2
h = Om[1] - Om[0]
check_close(2 * h * np.sum(a2F / Om), lam, "normalisation gives lambda", tol=1e-3)
check_close(im_sigma(0.1, 1e-4, Om, a2F)[0], -np.pi * lam * 10e-3, "far from E_F, T = 0: -pi lambda Omega_D / 3", tol=1e-4)
kT = 0.2
check_close(im_sigma(0.0, kT, Om, a2F)[0], -np.pi * lam * kT, "high T: -pi lambda k T", tol=5e-3)
```

**Line by line.**

- `expm1` keeps $\ee^x-1$ accurate for small $x$.
- The function is even in $\omega$ here because the electron band is symmetric and wide.
- At high $T$: $2b\approx2T/\Omega$ and $\int\frac{\alpha^2F}{\Omega}=\frac\lambda2$.
:::

:::quiz single
At 1000 K the width of a copper band near $E_F$ is 75 meV from phonons. Which $\lambda$ follows?
- [ ] 0.01
- [x] 0.14
- [ ] 1.4
- [ ] 7.5
> $\Gamma=2\pi\lambda k_BT$ with $k_BT=86$ meV gives $\lambda=75/541=0.14$, the known value.
:::

## 16.3 Kinks and mass

The real part near the Fermi level is $\Re\Sigma\approx-\lambda\omega$, so

$$Z=\frac1{1+\lambda},\qquad\frac{m^*}{m}=1+\lambda ,$$

for $|\omega|\ll\omega_D$ only. For $|\omega|\gg\omega_D$ the bare band returns. In photoemission the band shows a **kink** at the phonon energy. For one Einstein mode at $\Omega$: $\Re\Sigma=-\frac{\lambda\Omega}2\ln\left|\frac{\Omega+\omega}{\Omega-\omega}\right|$.

The specific heat, measured at low temperature, contains the heavy mass. The *shape* of the Fermi surface doesn't change (module 19), nor does the spin susceptibility.

:::widget kink
:::

:::quiz single
Specific heat of lead gives $m^*/m\approx2.2$ relative to the band value, cyclotron mass the same, but optical experiments at 1 eV find the band mass. Why?
- [ ] Measurement errors
- [x] At 1 eV the lattice can't follow, and the electron has left its dent behind
- [ ] Light has no mass
- [ ] Phonons absorb the light
> $\Re\Sigma\to0$ for $\omega\gg\omega_D$. Mass enhancement is a low-energy property. Lead has $\lambda\approx1.5$ minus band effects.
:::

## 16.4 Band gaps and temperature

In a semiconductor there is no Fermi surface, and all bands contribute as intermediate states. In the adiabatic limit both diagrams give a shift proportional to the occupation:

$$\Delta E_n(T)=\sum_{\mathbf q}\frac{\partial E_n}{\partial n_{\mathbf q}}\left[b_{\mathbf q}(T)+\tfrac12\right],\qquad\frac{\partial E_n}{\partial n_{\mathbf q}}=\text{Fan}+\text{Debye–Waller}.$$

(Allen, Heine and Cardona.) The two are large, with opposite sign. Translation invariance ties them together, so *neither may be left out*. The **½** remains at $T=0$: zero-point motion lowers the gap of diamond by about 0.6 eV at the zone centre (0.3 to 0.4 eV for the indirect gap) and that of silicon by 0.06 eV. GW gaps should be corrected by this before comparing with experiment. High-temperature limit: linear, a few $k_B$ per degree.

:::exercise Zero-point shift from data
A gap follows $E(T)=E_0-a\left[1+\frac{2}{\ee^{\Theta/T}-1}\right]$. Write `zero_point(E300, E600, E0K, Theta)` that finds $a$ from the difference of the gaps at 300 and 600 K and returns `(a, bare gap)`, with `E0K` the gap at $T=0$.

```python starter
import numpy as np

def zero_point(E300, E600, E0K, Theta):
    a = (E300 - E600) / 300
    return a, E0K
```

```python solution
import numpy as np

def zero_point(E300, E600, E0K, Theta):
    n = lambda T: 2 / np.expm1(Theta / T)
    a = (E300 - E600) / (n(600) - n(300))
    return a, E0K + a
```

```python tests
import numpy as np
gap = lambda T, E0=1.23, a=0.06, Th=420: E0 - a * (1 + (2 / np.expm1(Th / T) if T else 0))
r = zero_point(gap(300), gap(600), gap(0), 420)
check_close(r, (0.06, 1.23), "recovers both numbers", tol=1e-9)
```

**Line by line.**

- At $T=0$ the bracket is 1: the gap is already smaller by $a$ than that of a rigid lattice.
- One can also extrapolate the linear high-$T$ part back to $T=0$: it meets the bare gap $E_0$.
:::

:::quiz single
A calculation of the temperature dependence of a gap uses only the Fan term and finds a shift three times too large. What is missing?
- [ ] More k points
- [x] The Debye–Waller term
- [ ] Spin–orbit coupling
- [ ] Excitons
> The two are large and partly cancel. Translation invariance links them.
:::

## 16.5 Other scenarios

- **Polar optical phonons** (Fröhlich): $|g_{\mathbf q}|^2\propto\frac{1}{q^2}\left(\frac1{\varepsilon_\infty}-\frac1{\varepsilon_0}\right)$. Long-range, dominant in GaAs, perovskites, nitrides (next module).
- **Acoustic phonons, deformation potential**: $|g|^2\propto q$. Width $\propto T$ in 3D semiconductors, mobility $\propto T^{-3/2}$.
- **The phonon's own self-energy** $\Pi(\mathbf q,\omega)=\sum|g|^2\chi_0$: softening near $2k_F$ (Kohn anomaly), Peierls instability in 1D, line width $\gamma=2\pi\omega\lambda_{\mathbf q}\rho_F\omega$ (Allen's formula).
- **Transport** needs $\alpha^2_{tr}F$ with the factor $1-\cos\theta$: $\rho\propto T^5$ at low $T$ (Bloch), $\propto\lambda_{tr}T$ at high.

:::quiz multi
Where does Migdal's theorem fail?
- [x] In very narrow or flat bands with $E_F\lesssim\hbar\omega$
- [x] In lightly doped semiconductors and SrTiO₃
- [ ] In aluminium
- [x] When phonons couple only at $q\to0$, so that electron and lattice velocities match
> The small parameter is the ratio of velocities. It fails if electrons are slow, or for small momentum transfer.
:::

## This module on one page

- $\Sigma$: emission and absorption, with $b+1-f$ and $b+f$.
- $\alpha^2F$ and $\lambda$. $m^*/m=1+\lambda$, kink at $\omega_{ph}$, width $2\pi\lambda k_BT$ at high $T$.
- Migdal: one diagram, error $\sim\omega_D/E_F$.
- Semiconductors: Fan *plus* Debye–Waller, zero-point shift.

| Common mistake | Better |
|---|---|
| Fan term alone for a gap | Add Debye–Waller |
| $\lambda$ from the velocity ratio with an arbitrary bare band | Check with the width at high $T$ |

## Challenge questions

**1.** Why is $2\Delta E$ from phonons independent of the ionic mass at high temperature but not at $T=0$?

:::answer
$|g|^2\propto\frac1{M\omega}$, and with $b\approx\frac T{\omega}$ the shift is $\propto\frac{T}{M\omega^2}$: the spring constant, no mass. At $T=0$ the factor is $\frac1{M\omega}\propto M^{-1/2}$. Isotope experiments on the gap (diamond with ¹³C) measure the zero-point shift this way.
:::

**2.** An impurity contributes $-\Im\Sigma=5$ meV. How do you separate it from the phonon part?

:::answer
Elastic scattering is independent of $\omega$ and $T$ near the Fermi level: it's the value of the width at $\omega=0$ for $T\to0$. The phonon part starts at zero and has its step at $\omega_{ph}$. Electron–electron scattering adds a term $\propto\omega^2$.
:::

## Plan your project: make a kink and analyse it

Generate $A(k,\omega)$ for a linear band with $v=2$ eV Å coupled with $\lambda=1$ to a Debye-like spectrum up to 60 meV, at $T=20$ K and 200 K, plus 3 meV impurity width. Then act as the experimentalist: from cuts at fixed energy (momentum distribution curves) find the peak position and width, extract $\Re\Sigma$ and $\Im\Sigma$, $\lambda$ from the slope, and test Kramers–Kronig.

**Plan before you code.** At fixed $\omega$, $A$ is a Lorentzian in $k$: peak at $vk=\omega-\Re\Sigma$, half width $|\Im\Sigma|/v$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

kB, v, lam, imp = 8.617e-5, 2.0, 1.0, 3e-3
Om = (np.arange(600) + 0.5) * 60e-3 / 600; h = Om[1] - Om[0]
a2F = lam * (Om / 60e-3) ** 2                                 # normalised: 2 int a2F/Om = lam
w = np.linspace(-1.5, 1.5, 6001)

def sigma(T):
    t = kB * T
    f = lambda x: 0.5 * (1 - np.tanh(x / 2 / t))
    im = -np.pi * h * (a2F * (2 / np.expm1(Om / t) + f(Om + w[:, None]) + f(Om - w[:, None]))).sum(1)
    im0 = -np.pi * h * np.sum(a2F * (2 / np.expm1(Om / t) + 1))   # value far away: subtract, it has no real part
    return mb.kk_real(w, im - im0) + 1j * (im - imp)

k = np.linspace(-0.4, 0.4, 16001)                             # 1/Angstrom, from k_F
for T in (20, 200):
    S = sigma(T)
    print(f"T = {T} K")
    print("   energy (meV)   peak k-kF   half width    Re Sigma out / in (meV)    Im Sigma out / in (meV)")
    es, rs = [], []
    for E in (-0.005, -0.010, -0.020, -0.040, -0.060, -0.100, -0.200):
        i = np.argmin(abs(w - E))
        A = -(1 / (w[i] - v * k - S[i])).imag / np.pi          # one momentum distribution curve
        kp = k[np.argmax(A)]; hw = np.sum(A > A.max() / 2) * (k[1] - k[0]) / 2
        re, im = w[i] - v * kp, -v * hw
        es.append(w[i]); rs.append(re)
        print(f"   {E*1e3:8.0f}      {kp:8.4f}    {hw:7.4f}       {re*1e3:7.2f} / {S[i].real*1e3:6.2f}             {im*1e3:7.2f} / {S[i].imag*1e3:6.2f}")
    print(f"   slope of Re Sigma at the Fermi level: lambda = {-rs[0]/es[0]:.2f};  from the width at E_F: "
          f"{(-S[3000].imag-imp)/(np.pi*kB*T):.2f}")
S = sigma(20)
i, j = np.argmin(abs(w + 0.01)), np.argmin(abs(w + 0.4))
vel = lambda a: v / (1 - (S[a + 4].real - S[a - 4].real) / (w[a + 4] - w[a - 4]))
print(f"velocity at -10 meV: {vel(i):.2f} eV A, at -400 meV: {vel(j):.2f} eV A, ratio {vel(j)/vel(i):.2f}")
```

The program prints:

```text
T = 20 K
   energy (meV)   peak k-kF   half width    Re Sigma out / in (meV)    Im Sigma out / in (meV)
         -5       -0.0050     0.0015          5.10 /   5.11               -3.10 /  -3.10
        -10       -0.0102     0.0017         10.50 /  10.46               -3.40 /  -3.40
        -20       -0.0211     0.0027         22.10 /  22.12               -5.50 /  -5.52
        -40       -0.0433     0.0110         46.70 /  46.67              -22.00 / -21.98
        -60       -0.0536     0.0312         47.20 /  47.23              -62.35 / -62.35
       -100       -0.0599     0.0329         19.80 /  19.77              -65.85 / -65.85
       -200       -0.1046     0.0329          9.20 /   9.19              -65.85 / -65.85
   slope of Re Sigma at the Fermi level: lambda = 1.02;  from the width at E_F: 0.01
T = 200 K
   energy (meV)   peak k-kF   half width    Re Sigma out / in (meV)    Im Sigma out / in (meV)
         -5       -0.0048     0.0146          4.60 /   4.62              -29.25 / -29.28
        -10       -0.0096     0.0151          9.20 /   9.16              -30.15 / -30.15
        -20       -0.0188     0.0168         17.70 /  17.72              -33.55 / -33.57
        -40       -0.0352     0.0231         30.30 /  30.31              -46.25 / -46.26
        -60       -0.0467     0.0309         33.40 /  33.37              -61.90 / -61.90
       -100       -0.0613     0.0393         22.60 /  22.60              -78.55 / -78.54
       -200       -0.1048     0.0407          9.50 /   9.48              -81.45 / -81.44
   slope of Re Sigma at the Fermi level: lambda = 0.92;  from the width at E_F: 0.48
velocity at -10 meV: 0.95 eV A, at -400 meV: 2.02 eV A, ratio 2.12
```

**Line by line.**

- `im0` is the constant value of $\Im\Sigma$ far from the Fermi level. A constant has no Kramers–Kronig partner, and subtracting it makes the integral converge quickly.
- In a momentum cut $\Sigma$ is constant, so the line is a perfect Lorentzian: position and width give the two parts of $\Sigma$ directly. The table shows that analysis returns what was put in.
- At 20 K the slope gives $\lambda$ close to 1. The width at $E_F$ doesn't, because the phonons are frozen.
- At 200 K the kink is rounded and the slope a little too small. The width at $E_F$ has grown, but reaches only half of $\pi\lambda k_BT$: 200 K correspond to 17 meV, still well below the phonons at 60 meV. The high-temperature law needs $k_BT\gtrsim\hbar\omega$.
- The velocity changes by a factor close to $1+\lambda$ across the kink.
:::

**Going further.** Suppose the bare band is unknown and slightly curved. Fit it by demanding Kramers–Kronig consistency.

## The research frontier

Electron–phonon self-energies from first principles (EPW, ABINIT, Perturbo) with Wannier interpolation on millions of $k$ points are routine; GW-level coupling and combination with cumulants are recent. Neural networks now predict coupling matrix elements of whole materials classes.

**Read next.** Module 17: when the coupling is strong or the band is empty.

## Sixteen books, one chapter

:::merge
all: Emission and absorption of phonons give a self-energy with a kink at the phonon energy and mass 1 + λ.
mahan 1:16.1; 7:16.1,16.3,16.5 | has a whole chapter on Fröhlich, metals and strong coupling.
agd 2:16.1; 3:16.1 | gives Migdal's estimate and the diagram rules with phonons.
fetter 12:16.1,16.3 | derives the coupled system and the vertex theorem.
bruus 3:16.1; 17:16.1,16.2,16.5 | proceeds from free phonons to the jellium model with ions.
mattuck 16:16.5 | reprints a classic introduction to phonons as many-body objects.
coleman 8:16.1,16.3; 15:16.2 | computes mass and width explicitly.
altland 4:16.1 | integrates out phonons to get a retarded attraction.
stefanucci 16:16.1,16.4 | gives the exact Hedin–Baym equations with moving nuclei, new in the second edition.
martin 2:16.3 | shows where kinks appear in experiments.
differ: Some books put the factor 1/√N or √(ħ/2Mω) into g, others not. Compare λ, which has no convention.
:::

**Further reading on this topic**

:::books
giustino | The whole review | Theory and first-principles practice
mahan | Chapter 7 | Analytic results
:::
