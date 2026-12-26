---
title: "Non-Equilibrium: the Contour and Langreth's Rules"
part: Part V · Response and Non-Equilibrium
focus: ★★★ Core
time: 8 h
summary: Green's functions out of equilibrium. Why ordinary time ordering fails; the closed time contour; four functions and two that matter; equilibrium as a special case; Langreth's rules; the Keldysh equation for the lesser function; self-energies with occupation; the Keldysh rotation; and the link to Boltzmann's equation. Project - a level attached to a bath in real time, two ways.
tag: Two questions instead of one. Which states exist, and which are occupied?
first: 1,2,3,5
---

In equilibrium occupation is fixed by the Fermi function. Under a voltage or a laser pulse it isn't. Then we need *two* independent functions: $G^R$ for the states and $G^<$ for their occupation. The good news: every diagram of the previous modules stays the same. Only the time axis changes.

:::start
plain: A map shows the streets. A traffic report shows where cars are right now. In quiet times you can guess the traffic from the map and the hour. On a day with a marathon you need a separate report. The lesser Green's function is that report.
can: explain the contour
can: apply Langreth's rules to any self-energy
can: solve the Keldysh equation for a small system
words: Keldysh contour, lesser Green's function, Langreth rules, Keldysh equation, distribution function, wide-band limit, kinetic equation
:::

## 26.1 A detour in time

An expectation value at time $t$ is $\bra{\Psi_0}U^\dagger(t)AU(t)\ket{\Psi_0}$: forward in time, then *back*. In equilibrium one can avoid the way back, since switching on and off adiabatically returns the ground state up to a phase. Out of equilibrium the final state is unknown. So keep both parts: a **contour** $\gamma$ from $t_0$ to $t$ (branch $-$) and back (branch $+$), with a tail to $t_0-\ii\beta$ for the initial thermal state.

:::feyn The contour: forward, backward, and an imaginary track for the initial state
g 0 1 7 1
g 7 1.5 0 1.5
t 3.5 0.7 forward (−)
t 3.5 2 backward (+)
g 0 1.5 0 3
t 0.9 2.6 t₀−iβ
t 7.4 1.25 t
:::

Operators are ordered along the contour. Wick's theorem holds, so does Dyson's equation

$$G(z,z')=G_0(z,z')+\int_\gamma\dd z_1\dd z_2\,G_0(z,z_1)\Sigma(z_1,z_2)G(z_2,z'),$$

and *every* self-energy: $\Sigma=\ii GW$, $U^2GGG$, $\ii g^2DG$, all with $z$ on the contour.

## 26.2 Four functions

Putting $z,z'$ on branches gives

$$G^<(t,t')=\ii\langle c^\dagger(t')c(t)\rangle,\quad G^>(t,t')=-\ii\langle c(t)c^\dagger(t')\rangle,\quad G^R=\theta(t-t')(G^>-G^<),\quad G^A=(G^R)^\dagger .$$

$G^R-G^A=G^>-G^<$. Density: $n(t)=-\ii G^<(t,t)$. In equilibrium (or a steady state, after Fourier transformation):

$$G^<=\ii\,2\pi f A,\quad G^>=-2\pi\ii(1-f)A\quad\text{(only in equilibrium)}.$$

:::quiz single
Two systems have the same $G^R$ but different $G^<$. They have
- [x] the same states with different occupation
- [ ] different Hamiltonians
- [ ] the same density
- [ ] different energy levels
> A laser pulse can change $G^<$ within femtoseconds, while bands change little.
:::

## 26.3 Langreth's rules

Turn contour integrals into real-time ones:

| Contour | Retarded | Lesser |
|---|---|---|
| $C=\int AB$ | $C^R=A^RB^R$ | $C^<=A^RB^<+A^<B^A$ |
| $D=\int ABC$ | $D^R=A^RB^RC^R$ | $D^<=A^RB^RC^<+A^RB^<C^A+A^<B^AC^A$ |
| $C(z,z')=A(z,z')B(z,z')$ | $A^<B^R+A^RB^<+A^RB^R$ | $A^<B^<$ |
| $D(z,z')=A(z,z')B(z',z)$ | $A^<B^A+A^RB^<$ | $A^<B^>$ |

Applied to Dyson's equation:

$$\boxed{\;G^<=G^R\,\Sigma^<\,G^A\;+\;(1+G^R\Sigma^R)\,G_0^<\,(1+\Sigma^AG^A)\;}$$

The **Keldysh equation**. The second term is memory of the initial state. It dies out in a steady state.

:::exercise Langreth on a grid
On a time grid with step $h$ functions are matrices and integrals matrix products times $h$. For one level at $\epsilon$ and a self-energy from a second level at $\epsilon_2$, coupling $V$ (both functions known), check the rule. Write `lesser_product(AR, AL, BR, BL, h)` for $C^<$ where $C=\int AB$, given retarded and lesser matrices.

```python starter
import numpy as np

def lesser_product(AR, AL, BR, BL, h):
    return h * (AL @ BL)
```

```python solution
import numpy as np

def lesser_product(AR, AL, BR, BL, h):
    return h * (AR @ BL + AL @ BR.conj().T)
```

```python tests
import numpy as np
h, N = 0.01, 600
t = np.arange(N) * h
th = np.tril(np.ones((N, N))) - 0.5 * np.eye(N)         # step function, 1/2 on the diagonal
dt = t[:, None] - t
g = lambda e: np.exp(-1j * e * dt)
R = lambda e: -1j * th * g(e)
L = lambda e, n: 1j * n * g(e)
C = lesser_product(R(0.5), L(0.5, 0.3), R(-0.4), L(-0.4, 0.9), h)
# exact: contour integral for two free levels starting at t0 = 0
a, b = 0.5, -0.4
T, S = 5.0, 3.0; i, j = 500, 300
F1 = -1j * 1j * 0.9 * np.exp(-1j * a * T + 1j * b * S) * (np.exp(1j * (a - b) * T) - 1) / (1j * (a - b))
F2 = 1j * 0.3 * 1j * np.exp(-1j * a * T + 1j * b * S) * (np.exp(1j * (a - b) * S) - 1) / (1j * (a - b))
check_close(C[i, j], F1 + F2, "agrees with the analytic integral", tol=2e-2)
```

**Line by line.**

- $B^A=(B^R)^\dagger$ is the conjugate transposed matrix in time.
- $A^<B^<$ (starter) appears only in the rule for *products at equal arguments*, not for convolutions.
:::

:::quiz single
What is $\Sigma^<$ for second Born, $\Sigma(z,z')=U^2G(z,z')G(z,z')G(z',z)$?
- [ ] $U^2G^<G^<G^<$
- [x] $U^2G^<(t,t')\,G^<(t,t')\,G^>(t',t)$
- [ ] $U^2G^RG^RG^A$
- [ ] zero
> Products at equal contour arguments keep the branch, and swapped arguments exchange $<$ and $>$. Meaning: two particles were there, one hole: scattering *into* the state. $\Sigma^<$ is the in-scattering rate, $\Sigma^>$ the out-scattering rate.
:::

## 26.4 Where occupation comes from

In a steady state: $G^<=G^R\Sigma^<G^A$. For one level between leads $\Sigma^<=\ii(\Gamma_Lf_L+\Gamma_Rf_R)$ and

$$G^<=\ii A_{\text{level}}2\pi\,\frac{\Gamma_Lf_L+\Gamma_Rf_R}{\Gamma_L+\Gamma_R}:$$

a **two-step distribution**, not a Fermi function. A local tunnelling probe in a biased wire indeed saw two steps (Saclay 1997). Electron–electron collisions round it off to a hot Fermi function.

:::widget keldysh
:::

:::exercise Two steps
For $\Gamma_L=\Gamma_R$, temperature $T$ and bias $V$, write `heat_temperature(V, T)`: the temperature of a Fermi function with the same energy content as the two-step function. (Use $\int\omega\,[f(\omega)-\theta(-\omega)]\dd\omega=\frac{\pi^2T^2}{6}$, and for a shifted step $\frac{(V/2)^2}{2}$ extra.)

```python starter
import numpy as np

def heat_temperature(V, T):
    return T + V / 2
```

```python solution
import numpy as np

def heat_temperature(V, T):
    return np.sqrt(T**2 + 3 * V**2 / (4 * np.pi**2))
```

```python tests
import numpy as np
w = np.linspace(-20, 20, 400001); h = w[1] - w[0]
f = lambda x, T: 0.5 * (1 - np.tanh(x / 2 / T))
V, T = 2.0, 0.1
E = np.sum(w * (0.5 * f(w - V / 2, T) + 0.5 * f(w + V / 2, T) - (w < 0))) * h
Te = heat_temperature(V, T)
check_close(np.sum(w * (f(w, Te) - (w < 0))) * h, E, "same energy", tol=1e-4)
check_close(heat_temperature(0, 0.3), 0.3, "no bias")
```

**Line by line.**

- The result $k_BT_e=\frac{\sqrt3}{2\pi}eV$ in the middle of a long wire is the famous hot-electron formula; it explains shot noise $\frac{\sqrt3}{4}$ of the full value.
:::

:::quiz single
In a short wire at bias $V$ the distribution has two steps. If the wire is made much longer than the electron–electron scattering length it becomes
- [ ] a delta function
- [ ] zero
- [ ] three steps
- [x] a smooth Fermi function with a raised temperature
> Collisions share energy among the electrons, but keep it in the electron system.
:::

## 26.5 Keldysh rotation and kinetic equations

With $G^K=G^>+G^<$ the matrix $\begin{pmatrix}G^R&G^K\\0&G^A\end{pmatrix}$ multiplies like ordinary matrices: Langreth's rules are automatic. In equilibrium $G^K=(1-2f)(G^R-G^A)$.

If fields vary slowly, transform to mean time $T$ and energy $\omega$ (Wigner), expand in gradients, and get a **kinetic equation**

$$\left[\partial_T+\mathbf v\cdot\nabla+\mathbf F\cdot\partial_{\mathbf k}\right]f=-\ii\Sigma^<(1-f)-\ii\Sigma^>f .$$

(With $\Sigma^<=\ii\cdot$ in-rate.) Golden-rule self-energies give **Boltzmann's equation**. The Green's function version holds beyond: strong scattering, collisions with finite duration, no quasiparticles.

:::quiz multi
Which statements are right?
- [x] In equilibrium $\Sigma^<$ and $\Sigma^>$ obey detailed balance $\Sigma^>=-\ee^{\beta\omega}\Sigma^<$
- [x] For free electrons $G^R$ doesn't depend on occupation
- [ ] New Feynman diagrams are needed out of equilibrium
- [x] Out of equilibrium $G^R$ also depends on occupation, through $\Sigma^R$
> Same diagrams, other time axis. Interacting spectral functions change with bias or after a pulse.
:::

## This module on one page

- Contour forward and back, plus $-\ii\beta$ for the initial state.
- $G^R$: states. $G^<$: occupied ones. $n=-\ii G^<(t,t)$.
- Langreth: $(AB)^<=A^RB^<+A^<B^A$.
- $G^<=G^R\Sigma^<G^A$ (+ initial term).
- $\Sigma^<$ in, $\Sigma^>$ out.

| Common mistake | Better |
|---|---|
| $G^<=2\pi\ii fA$ under bias | Solve the Keldysh equation |
| Dropping the initial term too early | Only after all memory is lost; never for bound states |

## Challenge questions

**1.** Prove $C^<=A^RB^<+A^<B^A$.

:::answer
$t$ on the forward, $t'$ on the backward branch. Deform the contour into two loops, one from $t_0$ to $t$ and back, one from $t_0$ to $t'$ and back. On the first loop $B(z_1,t')$ is always $B^<$, while $A$ changes from $A^>$ to $A^<$: $\int^t(A^>-A^<)B^<=A^RB^<$. On the second $A=A^<$ and $B$ gives $-\int^{t'}(B^>-B^<)=B^A$.
:::

**2.** Show that current is conserved in a steady state if $\Sigma^{<,>}$ comes from a conserving approximation.

:::answer
The total rate into the system is $\int\operatorname{Tr}[\Sigma_{\rm tot}^<G^>-\Sigma_{\rm tot}^>G^<]=0$ from $G^<=G^R\Sigma^<_{\rm tot}G^A$ and $G^R-G^A=G^>-G^<$. $\Sigma_{\rm tot}$ = leads + interaction. So $I_L+I_R+I_{int}=0$. $I_{int}=\int\operatorname{Tr}[\Sigma_{int}^<G^>-\Sigma_{int}^>G^<]$ vanishes when $\Sigma_{int}[G]$ is built from the same $G$ (exchange of integration variables), and not otherwise.
:::

## Plan your project: a level and a bath in real time

A level $\epsilon_0=0.2$, empty at $t=0$, is suddenly coupled to a bath with 200 levels between $-2$ and 2 (semicircular coupling), filled below $\mu=0$. Compute $n(t)$ (a) exactly by propagating the one-particle density matrix, (b) with the Keldysh equation on a time grid. Then drive the level with $\epsilon(t)=\epsilon_0+\cos t$.

**Plan before you code.** (b) $\Sigma^R(t,t')=-\ii\theta\sum V_k^2\ee^{-\ii\epsilon_k(t-t')}$, $\Sigma^<=\ii\sum V_k^2f_k\ee^{\dots}$. $G^R=(1-G_0^R\Sigma^R)^{-1}G_0^R$ as matrices with weight $h$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

Nb = 200
ek = -2 + 4 * (np.arange(Nb) + 0.5) / Nb
V = 0.5
Vk = V * np.sqrt(2 / np.pi / 4 * np.sqrt(4 - ek**2) * (4 / Nb))          # semicircle, sum Vk^2 = V^2
fk = (ek < 0).astype(float)
h, N = 0.02, 1001
t = np.arange(N) * h

def exact(drive):
    H = np.diag(np.concatenate([[0.0], ek])).astype(complex); H[0, 1:] = H[1:, 0] = Vk
    rho = np.diag(np.concatenate([[0.0], fk])).astype(complex)
    out = [0.0]
    U = None
    for n in range(N - 1):
        if U is None or drive:
            H[0, 0] = 0.2 + (np.cos(t[n] + h / 2) if drive else 0)
            e, v = np.linalg.eigh(H); U = (v * np.exp(-1j * e * h)) @ v.conj().T
        rho = U @ rho @ U.conj().T
        out.append(rho[0, 0].real)
    return np.array(out)

def keldysh(drive):
    E = 0.2 * t + (np.sin(t) if drive else 0)                             # integral of the level energy
    step = np.tril(np.ones((N, N))) - 0.5 * np.eye(N)                     # theta with 1/2 on the diagonal
    P = np.exp(-1j * np.outer(t, ek))
    SR = -1j * step * ((P * Vk**2) @ P.conj().T)
    SL = 1j * (P * (Vk**2 * fk)) @ P.conj().T
    g0 = -1j * step * np.exp(-1j * (E[:, None] - E))
    w = np.full(N, h)                                                     # retarded integrals start at t' : trapezoid via the 1/2 in theta
    GR = np.linalg.solve(np.eye(N) - (g0 * w) @ (SR * w), g0)
    w2 = w.copy(); w2[0] /= 2
    GL = (GR * w2) @ SL @ (GR * w2).conj().T                              # the empty level has no initial term
    return (-1j * np.diag(GL)).real, GR

for drive in (False, True):
    a = exact(drive); b, GR = keldysh(drive)
    print("driven level" if drive else "sudden coupling")
    print("    t     exact n(t)   Keldysh n(t)")
    for T in (0.5, 1, 2, 5, 10, 20):
        i = round(T / h)
        print(f"  {T:5.1f}    {a[i]:.5f}      {b[i]:.5f}")
    print(f"  largest difference {abs(a-b).max():.1e}")
z = np.linspace(-6, 0, 600001); D = 2.0
G = lambda w: 1 / (w - 0.2 - V**2 * 2 / D**2 * (w - np.sqrt(w - D + 0j) * np.sqrt(w + D + 0j)))
A = -G(z + 1e-5j).imag / np.pi
print("equilibrium occupation from the self-energy of module 7:", round(np.sum(A) * (z[1] - z[0]), 5))
```

The program prints:

```text
sudden coupling
    t     exact n(t)   Keldysh n(t)
    0.5    0.02975      0.02975
    1.0    0.10314      0.10313
    2.0    0.24926      0.24924
    5.0    0.31222      0.31221
   10.0    0.27252      0.27251
   20.0    0.26384      0.26383
  largest difference 2.4e-05
driven level
    t     exact n(t)   Keldysh n(t)
    0.5    0.02797      0.02796
    1.0    0.08310      0.08307
    2.0    0.16623      0.16622
    5.0    0.68262      0.68260
   10.0    0.42863      0.42862
   20.0    0.19565      0.19565
  largest difference 2.6e-05
equilibrium occupation from the self-energy of module 7: 0.26413
```

**Line by line.**

- `exact` propagates the density matrix of all 201 levels: brute force, no Green's functions.
- `keldysh` knows the bath only through $\Sigma^R$ and $\Sigma^<$. Time functions are 1001 × 1001 matrices, and Dyson's equation is a linear solve.
- The two agree to three digits or better, limited by the time step: the bath can be eliminated in real time as well.
- Without drive $n(t)$ rises, overshoots slightly and settles at the equilibrium value from $\int fA$: thermalisation by a bath.
- With drive the occupation follows the level with delay and never settles.
- The recurrence time $2\pi/\Delta\epsilon\approx314$ of the finite bath lies far beyond the plotted range.
:::

**Going further.** Attach a second bath with another $\mu$ and compute both currents. Their sum equals $\dot n$.

## The research frontier

Full contour theories now simulate pump–probe photoemission from first principles. Quantics tensor trains compress two-time functions and extend simulations to much longer times.

**Read next.** Module 27: the same equations in steady state, with interaction.

## Sixteen books, one chapter

:::merge
all: Ordering along a closed time contour keeps the diagram rules out of equilibrium and doubles the information in G.
stefanucci 3:26.1; 4:26.1; 5:26.2,26.3; 6:26.2; 9:26.3 | builds the whole of many-body theory on the contour. It's the main source for this part.
altland 11:26.5; 12:26.1,26.5 | gives the field-integral version, after classical stochastic dynamics.
mahan 3:26.2 | adds a short section on non-equilibrium Green's functions.
bruus 5:26.1; 7:26.4 | prepares time-dependent quantum theory and mesoscopic distributions.
economou 2:26.1; 11:26.2 | discusses time-dependent Green's functions of one particle and several kinds of G.
fetter 9:26.2 | stays in linear response, with real-time functions at finite temperature.
coleman 9:26.2 | proves the fluctuation–dissipation theorem used here.
kadanoff 6:26.5; 7:26.5; 8:26.3; 9:26.5 | is the source: kinetic equations from Green's functions.
differ: Branch names (+ and − exchanged), and G^K with or without a factor ½. G^< and G^> are the same everywhere up to i.
:::

**Further reading on this topic**

:::books
stefanucci | Chapters 4 to 6 | The contour, carefully
rammer | First half | Diagram technique in the Keldysh matrix form
:::
