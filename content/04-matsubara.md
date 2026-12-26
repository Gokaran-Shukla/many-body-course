---
title: "Imaginary Time and Matsubara Sums"
part: Part I · The Tools
focus: ★★★ Core
time: 7 h
summary: Finite temperature made simple. Imaginary time and its periodicity; Matsubara frequencies for fermions and bosons; sums by contour integration and a table of the ones you need; the high-frequency tail and how to treat it numerically; Fourier transforms between imaginary time and frequency; from the imaginary to the real axis; and particle–hole bubbles as a first two-particle sum. Project - a tested toolbox for Matsubara numerics.
tag: At finite temperature time becomes a circle, and integrals over frequency become sums.
first: 1,2,3,4
---

Diagram rules at finite temperature are simple in **imaginary time** and awkward in real time. The price is a final step back to the real axis. This module gives you the sums and the numerical habits used in nearly all later projects.

:::start
plain: A temperature is like a clock face. Imaginary time runs around the dial with circumference 1/T and comes back to the start. Waves on a circle can only have certain frequencies, and these are the Matsubara frequencies.
can: do Matsubara sums by hand with a contour
can: do them on a computer without losing accuracy in the tail
can: move between imaginary time and frequency
words: imaginary time, Matsubara frequency, Matsubara sum, high-frequency tail, analytic continuation, particle–hole bubble, contour integration
:::

## 4.1 Why imaginary time

The Boltzmann factor $\ee^{-\beta H}$ looks like time evolution $\ee^{-\ii Ht}$ with $t=-\ii\beta$. So define $c(\tau)=\ee^{\tau H}c\,\ee^{-\tau H}$ and

$$G(\tau)=-\langle T_\tau\,c(\tau)c^\dagger(0)\rangle ,\qquad0<\tau<\beta .$$

Two facts make it useful:

- It has no oscillations: $G(\tau)=-(1-f(\epsilon))\,\ee^{-\epsilon\tau}$ for a free level.
- It is antiperiodic for fermions, $G(\tau+\beta)=-G(\tau)$, and periodic for bosons. That follows from moving operators around inside the trace.

At the ends $G(0^+)=-(1-n)$ and $G(\beta^-)=-n$.

## 4.2 The frequencies

A function on a circle has a Fourier series:

$$G(\ii\omega_n)=\int_0^\beta\dd\tau\,\ee^{\ii\omega_n\tau}G(\tau),\qquad G(\tau)=\frac1\beta\sum_n\ee^{-\ii\omega_n\tau}G(\ii\omega_n),$$

with $\omega_n=(2n+1)\pi/\beta$ for fermions and $\nu_n=2n\pi/\beta$ for bosons. The Lehmann representation shows that $G(\ii\omega_n)$ is the *same* function $G(z)$ as before, taken at points on the imaginary axis:

$$G(\ii\omega_n)=\int\frac{A(\omega)}{\ii\omega_n-\omega}\,\dd\omega,\qquad\text{free: }G_0=\frac{1}{\ii\omega_n-\xi_k}.$$

:::quiz single
Is there a fermionic Matsubara frequency at zero?
- [ ] Yes, $n=0$
- [x] No, the lowest are $\pm\pi T$
- [ ] Only at $T=0$
- [ ] Only for interacting systems
> Antiperiodicity forbids it. The distance $\pi T$ from the real axis is what temperature does: it smooths everything on that scale. Bosons do have $\nu=0$, the static response.
:::

## 4.3 Sums by contour

The function $-\beta f(z)$ has poles at all $\ii\omega_n$ with residue 1. So a sum becomes a contour integral, and by deforming the contour the sum over the poles of the *rest* of the integrand:

$$\frac1\beta\sum_nh(\ii\omega_n)=\sum_{\text{poles }z_j\text{ of }h}f(z_j)\operatorname{Res}h(z_j),\qquad\frac1\beta\sum_mh(\ii\nu_m)=-\sum_jb(z_j)\operatorname{Res}h(z_j),$$

with $b(z)=1/(\ee^{\beta z}-1)$, for functions that fall fast enough. The list to know:

| Sum | Result |
|---|---|
| $\frac1\beta\sum_n\frac{\ee^{\ii\omega_n0^+}}{\ii\omega_n-\xi}$ | $f(\xi)$ |
| $\frac1\beta\sum_n\frac{1}{(\ii\omega_n-\xi_1)(\ii\omega_n+\ii\nu-\xi_2)}$ | $\frac{f(\xi_1)-f(\xi_2)}{\ii\nu+\xi_1-\xi_2}$ |
| $\frac1\beta\sum_n\frac{1}{(\ii\omega_n-\xi_1)(\ii\nu-\ii\omega_n-\xi_2)}$ | $\frac{1-f(\xi_1)-f(\xi_2)}{\ii\nu-\xi_1-\xi_2}$ |
| $-\frac1\beta\sum_m\frac{2\Omega}{(\ii\nu_m)^2-\Omega^2}\,\frac{1}{\ii\omega_n-\ii\nu_m-\xi}$ | $\frac{b(\Omega)+1-f(\xi)}{\ii\omega_n-\Omega-\xi}+\frac{b(\Omega)+f(\xi)}{\ii\omega_n+\Omega-\xi}$ |

The second is the particle–hole **bubble**, the third the particle–particle bubble, the fourth the electron–phonon self-energy (module 16). Use $f(\xi+\ii\nu_m)=f(\xi)$ and $f(\xi+\ii\omega_n)=-b(\xi)$ to simplify.

:::exercise Check the table by brute force
Write `bubble_sum(x1, x2, m, beta, N)` that sums $\frac1\beta\sum\frac{1}{(\ii\omega_n-x_1)(\ii\omega_n+\ii\nu_m-x_2)}$ over $n=-N\ldots N-1$, and `bubble_exact(x1, x2, m, beta)`.

```python starter
import numpy as np

def bubble_sum(x1, x2, m, beta, N=20000):
    w = (2 * np.arange(N) + 1) * np.pi / beta
    return np.sum(1 / ((1j * w - x1) * (1j * w + 2j * np.pi * m / beta - x2))) / beta

def bubble_exact(x1, x2, m, beta):
    f = lambda x: 1 / (np.exp(beta * x) + 1)
    return (f(x1) - f(x2)) / (2j * np.pi * m / beta + x1 - x2)
```

```python solution
import numpy as np

def bubble_sum(x1, x2, m, beta, N=20000):
    w = (2 * np.arange(-N, N) + 1) * np.pi / beta
    return np.sum(1 / ((1j * w - x1) * (1j * w + 2j * np.pi * m / beta - x2))) / beta

def bubble_exact(x1, x2, m, beta):
    f = lambda x: 1 / (np.exp(beta * x) + 1)
    if m == 0 and abs(x1 - x2) < 1e-9:
        return -beta * f(x1) * (1 - f(x1))
    return (f(x1) - f(x2)) / (2j * np.pi * m / beta + x1 - x2)
```

```python tests
import numpy as np
check_close(bubble_sum(0.3, -0.5, 1, 4.0), bubble_exact(0.3, -0.5, 1, 4.0), "different energies, m = 1", tol=1e-4)
check_close(bubble_sum(0.3, -0.5, 0, 4.0), bubble_exact(0.3, -0.5, 0, 4.0), "static", tol=1e-4)
check_close(bubble_sum(0.2, 0.2, 0, 4.0), bubble_exact(0.2, 0.2, 0, 4.0), "equal energies: the derivative of f", tol=1e-4)
```

**Line by line.**

- Negative frequencies must be included. The starter sums only half of them.
- For equal energies at $\nu=0$ the formula is 0/0. Its limit is $f'(\xi)$.
- The summand falls as $1/\omega_n^2$, so the error of the plain sum is of order $\beta/N$: slow. The next section does better.
:::

:::quiz single
A Matsubara sum gives $\frac{f(\xi_1)-f(\xi_2)}{\ii\nu+\xi_1-\xi_2}$. What is its value for $\nu=0$ and $\xi_2\to\xi_1$?
- [ ] Infinite
- [ ] Zero
- [x] $f'(\xi_1)$
- [ ] 1
> It's the derivative of the Fermi function: only states within a few $T$ of the Fermi level can respond to a static field.
:::

## 4.4 The tail

At large frequency every $G$ behaves as $\frac1{\ii\omega_n}$, and the sum for $G(\tau)$ or the density converges painfully or not at all. The cure is always the same: **subtract a known function with the same tail, sum the difference numerically, and add the known sum exactly.**

$$G(\tau)=\frac1\beta\sum_n\ee^{-\ii\omega_n\tau}\left[G(\ii\omega_n)-\frac1{\ii\omega_n}\right]-\frac12,\qquad0<\tau<\beta .$$

:::widget matsu
:::

In the other direction, $\tau\to\ii\omega_n$, a plain rectangle rule fails at high frequency, since $\ee^{\ii\omega_n\tau}$ oscillates within one grid step. Interpolate $G(\tau)$ linearly (or with a spline) and integrate the exponential exactly. Both routines are in the library: `mb.iw_to_tau` and `mb.tau_to_iw`.

:::quiz multi
Your self-consistent program gives a density of 0.93 where it should be 1.00. What are likely causes?
- [x] Too few frequencies for a large bandwidth
- [x] The convergence factor $\ee^{\ii\omega_n0^+}$ was forgotten, so ½ is missing or counted wrongly
- [ ] Imaginary time is not real
- [x] The $1/\ii\omega_n$ tail was cut off in the sum
> The rule of thumb is $\omega_{\max}\gg$ bandwidth and $U$. With the tail treated exactly, a few hundred frequencies do what millions couldn't.
:::

## 4.5 Products become products

In imaginary time the second-order and GW self-energies are simple *products*: $\Sigma(\tau)=U^2G(\tau)^2G(-\tau)$ and $\Sigma(\tau)=-G(\tau)W(\tau)$, whereas Dyson's equation is a product in *frequency*. So programs go back and forth: solve Dyson in $\ii\omega_n$, form $\Sigma$ in $\tau$. The same holds for momentum and position. This saves enormous amounts of work, and it's the structure of modules 10, 12, 14 and 21.

Modern codes store $G(\tau)$ on a few tens of cleverly chosen points or basis functions (sparse sampling, intermediate representation, discrete Lehmann representation), with an accuracy of $10^{-10}$ even at $\beta D=10^5$.

## 4.6 Back to the real axis

If you have a *formula*, replace $\ii\omega_n\to\omega+\ii0^+$ after all sums are done and all Bose/Fermi functions simplified. If you have *numbers*, the step is an ill-posed problem: tiny errors grow exponentially. Padé approximants work for clean data, the maximum entropy method for noisy ones (module 32). Quantities near $\omega=0$ can be read directly:

$$Z\approx\left[1-\frac{\Im\Sigma(\ii\omega_0)}{\omega_0}\right]^{-1},\qquad A(0)\approx-\frac{\beta}{\pi}G(\tau=\beta/2).$$

:::exercise Two real-axis numbers from imaginary-axis data
Write `z_estimate(S0, beta)` for the value $\Sigma(\ii\omega_0)$, and `a0_estimate(Gt, beta)` for an array $G(\tau)$ on an even grid from 0 to $\beta$.

```python starter
import numpy as np

def z_estimate(S0, beta):
    return 1 / (1 + S0.imag)

def a0_estimate(Gt, beta):
    return -beta * Gt[0]
```

```python solution
import numpy as np

def z_estimate(S0, beta):
    w0 = np.pi / beta
    return 1 / (1 - S0.imag / w0)

def a0_estimate(Gt, beta):
    return -beta / np.pi * Gt[len(Gt) // 2]
```

```python tests
import numpy as np, mb
beta = 200.0
check_close(z_estimate(-0.8j * np.pi / beta, beta), 1 / 1.8, "Im Sigma = -0.8 w means Z = 1/1.8")
wn = mb.matsubara(beta, 4000)
tau, g = mb.iw_to_tau(mb.bethe(1j * wn), beta, 400)
check_close(a0_estimate(g, beta), 2 / np.pi, "semicircle at w = 0", tol=2e-3)
```

**Line by line.**

- $\Im\Sigma(\ii\omega)\approx\omega\,\partial\Re\Sigma/\partial\omega$ near zero, since $\Sigma$ is analytic.
- $G(\beta/2)=-\int\frac{A(\omega)}{2\cosh(\beta\omega/2)}\dd\omega$ is an average of $A$ over a window of a few $T$. Its weight is $\pi/\beta$.
:::

:::quiz single
You have Monte Carlo data for $G(\tau)$ and want the density of states at the Fermi level at low temperature. The most direct way is
- [ ] a Padé fit
- [x] $-\beta G(\beta/2)/\pi$
- [ ] the value $G(0)$
- [ ] a longer simulation in real time
> It averages the spectrum over a few $T$ around the Fermi level, with no continuation at all.
:::

## This module on one page

- $G(\tau)$ lives on a circle of length $\beta$: antiperiodic for fermions.
- $\omega_n=(2n+1)\pi T$ and $\nu_n=2n\pi T$.
- Sums: $f$ at the poles of the rest. Remember the bubble.
- Subtract the tail before you sum.
- Self-energies are products in $\tau$, Dyson's equation is a product in $\ii\omega_n$.

| Common mistake | Better |
|---|---|
| Continuing before simplifying $\ee^{\ii\beta\nu_m}=1$ | Simplify first |
| Rectangle rule for $\tau\to\ii\omega_n$ | Integrate the interpolation exactly |

## Challenge questions

**1.** Derive $\frac1\beta\sum_n\ee^{\ii\omega_n0^+}\frac1{\ii\omega_n-\xi}=f(\xi)$ and find what $\ee^{\ii\omega_n0^-}$ gives.

:::answer
With $\ee^{z0^+}f(z)$ the contour at infinity vanishes on both sides: the result is the residue at $z=\xi$, $f(\xi)$. With $0^-$ one must use $-f(-z)=f(z)-1$ instead, and the result is $f(\xi)-1$. The two limits are $G(\tau=0^\mp)$: they differ by the anticommutator 1. A symmetric sum without a factor gives the mean, $f-\frac12$.
:::

**2.** Why is the lowest fermionic frequency $\pi T$ an advantage for metals?

:::answer
At $\ii\omega_n$ the function $1/(\ii\omega_n-\xi_k)$ is smooth, on the scale $\pi T$, across the Fermi surface. No poles have to be hit. A momentum grid only needs a spacing smaller than $\pi T/v_F$. On the real axis one would need an artificial broadening.
:::

## Plan your project: a Matsubara toolbox

Test the two transforms of the library on a semicircular band. Find how the error depends on the number of frequencies and time points, compute the density and the kinetic energy with tails, and the local bubble $\chi_0(\ii\nu_m)=-\frac1\beta\sum_nG(\ii\omega_n)G(\ii\omega_n+\ii\nu_m)$ in two ways (direct sum and product in $\tau$).

**Plan before you code.** Bubble in time: $\chi_0(\tau)=-G(\tau)G(-\tau)=G(\tau)G(\beta-\tau)$. Transform with bosonic frequencies. Exact density: $\int f(\epsilon)\rho(\epsilon)\,\dd\epsilon$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

beta, mu, D = 20.0, 0.3, 1.0
e = np.linspace(-1, 1, 200001)
rho = 2 / np.pi * np.sqrt(1 - e**2)
integ = lambda y: np.sum((y[1:] + y[:-1]) / 2) * (e[1] - e[0])
n_exact, kin_exact = integ(rho * mb.fermi(e - mu, beta)), integ(rho * e * mb.fermi(e - mu, beta))

print("frequencies   density (plain)   density (tail)   error with tail")
for N in (50, 200, 800):
    wn = mb.matsubara(beta, N)
    G = mb.bethe(1j * wn + mu)
    plain = 0.5 + 2 / beta * G.real.sum()
    tail = mu / (np.pi * 2 * np.pi * N / beta)            # sum over n >= N of the next tail term, -mu/(i w)^2
    print(f"{N:8d}      {plain:.6f}          {plain+tail:.6f}         {abs(plain+tail-n_exact):.1e}")
print("exact density", round(n_exact, 6))

wn = mb.matsubara(beta, 2000)
G = mb.bethe(1j * wn + mu)
z = 1j * wn + mu
kin = 2 / beta * np.sum((z * G - 1).real)                 # sum of e G = z G - 1, which falls as 1/w^2
print(f"kinetic energy {kin:.6f}, exact {kin_exact:.6f}")

print("\ntime points   largest error of G(i w_n) after iw -> tau -> iw (first 200 frequencies)")
for M in (100, 400, 1600):
    tau, g = mb.iw_to_tau(G, beta, M)
    print(f"{M:8d}      {np.max(abs(mb.tau_to_iw(g, beta, 200) - G[:200])):.1e}")

tau, g = mb.iw_to_tau(G, beta, 4000)
chi_t = g * g[::-1]                                       # G(tau) G(beta - tau)
full = np.concatenate([np.conj(G[::-1]), G])              # all frequencies, negative ones first
print("\n m    bubble from tau    direct sum")
for m in (0, 1, 2, 5):
    nu = 2 * np.pi * m / beta
    y = chi_t * np.cos(nu * tau)
    a = np.sum((y[1:] + y[:-1]) / 2) * tau[1]
    b = -np.sum(full[: len(full) - m] * full[m:]).real / beta
    print(f"{m:2d}   {a:12.6f}   {b:12.6f}")
```

The program prints:

```text
frequencies   density (plain)   density (tail)   error with tail
      50      0.681177          0.687256         7.1e-06
     200      0.685729          0.687249         1.2e-07
     800      0.686869          0.687249         7.7e-09
exact density 0.687249
kinetic energy -0.181866, exact -0.181992

time points   largest error of G(i w_n) after iw -> tau -> iw (first 200 frequencies)
     100      1.0e-03
     400      5.8e-05
    1600      3.0e-06

 m    bubble from tau    direct sum
 0       0.727970       0.727463
 1       0.451204       0.450696
 2       0.292168       0.291660
 5       0.103181       0.102673
```

**Line by line.**

- `plain` uses only the $\frac12$ from the leading tail. The next term, $-\mu/(\ii\omega_n)^2$, is summed analytically from $N$ on, and removes most of the remaining error.
- Halving the grid step in $\tau$ reduces the error of the round trip about fourfold: the linear interpolation is second order.
- The bubble from the product in $\tau$ agrees with the direct double sum. In the product form the cost is one transform instead of a sum for every $m$, and this becomes decisive with momentum added.
- $\chi_0(0)$ tells how the occupation of one site reacts to a slow local field. It falls with $\nu_m$, since the electrons can't follow fast changes.
:::

**Going further.** Replace the even grid by one that is denser near 0 and $\beta$, and see how many points you save.

## The research frontier

The intermediate representation and the discrete Lehmann representation compress Green's functions to a few dozen numbers with controlled error, also for two-particle functions. Tensor-train ("quantics") formats go further and store functions of several frequencies and momenta with logarithmic cost.

**Read next.** Module 5: the diagrams themselves.

## Sixteen books, one chapter

:::merge
all: Temperature turns time into a circle, and frequency integrals into sums that contour integration solves.
fetter 7:4.1,4.2,4.3; 2:4.1 | has a complete derivation with many explicit sums.
agd 3:4.1,4.2,4.6 | introduced the method in its present form, with the link to real time.
mahan 3:4.1,4.2,4.3 | gives a long table of frequency sums.
mattuck 14:4.1,4.2 | shows how little changes compared with zero temperature.
bruus 11:4.1,4.2,4.3 | is the clearest step-by-step account.
coleman 8:4.1,4.2,4.3 | adds physical examples and warnings.
altland 3:4.1; 4:4.3 | reaches the same sums from the path integral.
stefanucci 5:4.1 | presents imaginary time as one branch of a general contour.
martin 5:4.2 | keeps the formalism for an appendix and uses it in the DMFT chapters.
negele 2:4.1 | derives the formalism from functional integrals.
kadanoff 1:4.1; 8:4.6 | invented the boundary condition in imaginary time and the way back.
differ: The sign of G(τ) and the letters for frequencies (ω_n, ip_n, ik_n). Mahan writes ip_n for fermions and iω_n for bosons.
:::

**Further reading on this topic**

:::books
bruus | Chapter 11 | Step by step
mahan | Sections of Chapter 3 on frequency summations | A reference table
:::
