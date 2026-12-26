---
title: "Perturbation Theory and Feynman Diagrams"
part: Part I · The Tools
focus: ★★★ Core
time: 9 h
summary: Where diagrams come from and how to turn them into numbers. The interaction picture and the S-matrix; Wick's theorem; first-order terms and their pictures; disconnected parts cancel; the rules at finite temperature in momentum space; signs, spin factors and symmetry; the diagrams of second order; practice in translating pictures into formulas; and what a divergent series means. Project - generate and evaluate the diagrams of the Hubbard atom to high order.
tag: Each picture is an integral. Learn to read the pictures, and you can write down any self-energy.
first: 1,2,4,5
---

Diagrams aren't decoration. Each one is a precise formula, and the rules for translation fit on one page. Whoever knows them can look at a physical process, draw it, and write the integral for its self-energy at once.

:::start
plain: Sheet music looks like dots on lines until you learn the rules. Then you hear it. Feynman diagrams are the sheet music of many-body theory: lines are travelling particles, wiggles are the forces between them.
can: use Wick's theorem to break up averages
can: apply the diagram rules, with signs and spin factors
can: write the integrals for the first self-energies
words: interaction picture, S-matrix, Wick's theorem, contraction, Feynman diagram, vertex, closed loop, connected diagram, linked cluster theorem, asymptotic series
:::

## 5.1 The expansion

Split $H=H_0+V$. In the interaction picture operators move with $H_0$, and the effect of $V$ is collected in the **S-matrix**, a time-ordered exponential:

$$G(\tau)=-\frac{\left\langle T_\tau\,S\,c(\tau)c^\dagger(0)\right\rangle_0}{\langle S\rangle_0},\qquad S=T_\tau\exp\!\left[-\int_0^\beta V(\tau')\,\dd\tau'\right].$$

$\langle\dots\rangle_0$ is an average with $H_0$ only. Expanding the exponential gives averages of products of *many* free operators.

## 5.2 Wick's theorem

For free particles such an average is a sum over all ways to pair creation with annihilation operators, each pair giving one $G_0$, with a sign for each exchange:

$$\langle T\,c_1c_2c^\dagger_{2'}c^\dagger_{1'}\rangle_0=G_0(1,1')G_0(2,2')-G_0(1,2')G_0(2,1') .$$

In general, the $n$-particle average is a **determinant** of $G_0$. That's the mathematical content of "free electrons know about each other only through Pauli's principle". It fails if $H_0$ contains interaction. This is why the starting point of the expansion must be solvable by one-particle methods.

:::exercise Wick as a determinant
Check the theorem on a small free system. Write `wick(rho, a, b)` for $\langle c^\dagger_{a_1}\cdots c^\dagger_{a_n}c_{b_n}\cdots c_{b_1}\rangle$ at equal times, with the density matrix $\rho_{ab}=\langle c^\dagger_ac_b\rangle$, as a determinant.

```python starter
import numpy as np

def wick(rho, a, b):
    return np.prod([rho[i, j] for i, j in zip(a, b)])
```

```python solution
import numpy as np

def wick(rho, a, b):
    return np.linalg.det(np.array([[rho[i, j] for j in b] for i in a]))
```

```python tests
import numpy as np, mb
rng = np.random.default_rng(0)
h = rng.normal(size=(4, 4)); h = h + h.T
c = mb.fock(4)
H = sum(h[i, j] * c[i].T @ c[j] for i in range(4) for j in range(4))
e, v = np.linalg.eigh(H); p = np.exp(-(e - e[0])); p /= p.sum()
R = (v * p) @ v.T
avg = lambda O: np.trace(R @ O)
rho = np.array([[avg(c[i].T @ c[j]) for j in range(4)] for i in range(4)])
check_close(wick(rho, [0, 1], [2, 3]), avg(c[0].T @ c[1].T @ c[3] @ c[2]), "four operators", tol=1e-9)
check_close(wick(rho, [0, 1, 2], [1, 3, 2]), avg(c[0].T @ c[1].T @ c[2].T @ c[2] @ c[3] @ c[1]), "six operators", tol=1e-9)
```

**Line by line.**

- The product alone (starter) is the direct term. The determinant adds all exchanges with their signs.
- Add an interaction to `H` and the test fails: the difference is the *correlated* part of the average.
:::

:::quiz single
Wick's theorem fails if the average is taken with
- [ ] a free Hamiltonian at finite temperature
- [ ] a quadratic Hamiltonian in a magnetic field
- [ ] a Slater determinant
- [x] an interacting Hamiltonian
> Only for quadratic Hamiltonians do averages factorise into pairs. The difference is called the connected or correlated part.
:::

## 5.3 First order

For $V=\frac12\sum V(\mathbf q)\,c^\dagger c^\dagger cc$ first order gives four kinds of pairings. In two of them the interaction isn't connected to the travelling particle. Those **disconnected** parts cancel exactly against the denominator $\langle S\rangle_0$ (linked cluster theorem), here and in every order. Two are left:

:::feyn Hartree: the particle feels the density of all others. Fock: it changes places with one of them.
g 0 2 1.2 2
g 1.2 2 2.4 2
w 1.2 2 1.2 1
g 1.2 1 1.2 1 0.45
t 1.2 2.6 Hartree
g 4.4 2 5.4 2
g 5.4 2 7.4 2
g 7.4 2 8.4 2
w 5.4 2 7.4 2 0.55
t 6.4 2.6 Fock (exchange)
:::

The $n!$ ways to label the interactions and the 2 ways to orient each cancel the $\frac1{n!}$ of the exponential and the $\frac12$ in $V$. So each *topologically different* diagram counts once.

:::quiz single
Why do disconnected diagrams not appear in $G$?
- [ ] They are small
- [ ] They violate conservation laws
- [ ] They would have the wrong sign
- [x] They cancel against the expansion of the denominator
> A part without connection to the travelling electron only changes the normalisation, and it cancels exactly in every order.
:::

## 5.4 The rules

For the self-energy $\Sigma(\mathbf k,\ii\omega_n)$ at finite temperature, with $k=(\mathbf k,\ii\omega_n)$:

1. Draw all connected diagrams with $n$ interaction lines, one line going in and one out, that **don't fall apart when a single electron line is cut**. Leave off the outer lines.
2. Each solid line: $G_0(k)=\frac{1}{\ii\omega_n-\xi_{\mathbf k}}$. Each wavy line: $-V(\mathbf q)$.
3. Momentum and frequency are conserved at each vertex. Spin is conserved along electron lines.
4. Sum over inner variables: $\frac1\beta\sum_{\ii\omega}\int\frac{\dd^3k}{(2\pi)^3}\sum_\sigma$.
5. A factor $(-1)$ for each **closed electron loop**. A closed loop also gives a spin sum, 2.
6. A line that begins and ends at the same interaction gets $\ee^{\ii\omega_n0^+}$.
7. The overall sign is fixed by the convention $G=G_0+G_0\Sigma G$, see below.

The safest way to fix signs is to calibrate on first order, where the answers are known: $\Sigma_H=+V(0)\,n$ and $\Sigma_F=-\int V(\mathbf k-\mathbf k')f(\xi_{k'})$. Each further interaction and each loop brings one more minus sign. In one line:

$$\boxed{\;\Sigma=(-1)^{n+F}\,2^{F}\sum\prod V\prod G_0\;}$$

for $n$ interactions and $F$ loops with $\frac1\beta\sum$ for each free frequency.

:::quiz single
A second-order diagram contains one closed loop. What are its sign and spin factor for a spin-independent interaction?
- [ ] $+2$
- [x] $(-1)^{2+1}\cdot2=-2$
- [ ] $-1$
- [ ] $+1$
> $n=2$, $F=1$. So $\Sigma=-2\,T\sum\int V(q)^2G_0(k+q)\,G_0(p)G_0(p+q)$. With $T\sum G_0G_0$ negative for the static bubble, this is a screening correction to exchange.
:::

## 5.5 Second order

Six kinds of pictures exist in second order for the self-energy that are connected. Four of them are first-order diagrams with a first-order piece inserted in an inner line. If we use *self-consistent* Hartree–Fock lines they're already included. Two are new:

:::feyn Second order: the bubble (left) and the exchange diagram (right)
g 0 2 0.8 2
g 0.8 2 3.2 2
g 3.2 2 4 2
w 0.8 2 0.8 0.6
w 3.2 2 3.2 0.6
g 0.8 0.6 3.2 0.6 0.35
g 3.2 0.6 0.8 0.6 0.35
g 5.6 2 6.3 2
g 6.3 2 7.5 2
g 7.5 2 8.7 2
g 8.7 2 9.9 2
g 9.9 2 10.6 2
w 6.3 2 8.7 2 0.55
w 7.5 2 9.9 2 -0.55
:::

$$\Sigma^{(2)}_{\rm bubble}(k)=-2\sum_{q,p}V(q)^2\,G_0(k+q)G_0(p)G_0(p-q),\qquad\Sigma^{(2)}_{\rm ex}(k)=+\sum_{q,p}V(q)V(p)\,G_0(k+q)G_0(k+q+p)G_0(k+p).$$

($\sum_q$ stands for $\frac1\beta\sum\int$.) Physically: the electron shakes up a particle–hole pair. In the exchange diagram the outgoing electron is the one that was knocked out. For the **Hubbard interaction**, which acts only between opposite spins, half of the first survives and the exchange term drops out:

$$\Sigma^{(2)}_\sigma(k)=-U^2\sum_{q,p}G_{0\sigma}(k+q)\,G_{0\bar\sigma}(p)\,G_{0\bar\sigma}(p-q).$$

:::exercise Evaluate the bubble diagram for one level
For the Hubbard atom at half filling take $G_0(\ii\omega_n)=1/\ii\omega_n$. In imaginary time $\Sigma(\tau)=-U^2G_0(\tau)^2G_0(-\tau)$ in our sign, with $G_0(\tau)=-\frac12$ and $G_0(-\tau)=+\frac12$ for $0<\tau<\beta$. Write `sigma2(n, U, beta)` that transforms this to $\ii\omega_n$ by the exact integral.

```python starter
import numpy as np

def sigma2(n, U, beta):
    w = (2 * n + 1) * np.pi / beta
    return U**2 / 4 * beta
```

```python solution
import numpy as np

def sigma2(n, U, beta):
    w = (2 * n + 1) * np.pi / beta
    g, gm = -0.5, 0.5
    sigma_tau = -U**2 * g**2 * gm                       # constant in tau: -U^2/8
    return sigma_tau * (np.exp(1j * w * beta) - 1) / (1j * w)
```

```python tests
import numpy as np
b = 5.0
w = np.pi / b
check_close(sigma2(0, 2.0, b), 2.0**2 / (4j * w), "U^2 / 4 i w: the exact self-energy of the atom")
check_close(sigma2(7, 1.3, b), 1.3**2 / (4j * 15 * w), "at every frequency")
```

**Line by line.**

- For fermionic frequencies $\ee^{\ii\omega_n\beta}=-1$, so the integral of a constant is $-2/\ii\omega_n$ times the constant.
- $-\frac{U^2}{8}\cdot\frac{-2}{\ii\omega_n}=\frac{U^2}{4\ii\omega_n}$. Second order gives the *exact* answer for the half-filled atom. This surprising fact is why the simple IPT solver of module 21 works at both weak and strong coupling.
:::

## 5.6 Practice in reading

Read these processes and match them with formulas in later modules:

| Picture | Process | $\Sigma$ | Module |
|---|---|---|---|
| line leaves into a lead and returns | embedding | $V^2g(\omega)$ | 7 |
| two dashed lines meeting at one cross | scattering twice off the same impurity | $n_iu^2G(\omega)$ | 8 |
| wavy line made of a chain of bubbles | screened exchange | $-\sum GW$ | 12 |
| two electrons exchanging many wavy lines | T-matrix | $\sum T\,G$ | 13 |
| dash-dotted line from the electron to itself | phonon emitted and absorbed | $-\sum g^2DG$ | 16 |
| electron turns into a hole | pairing | $\Delta$ off the diagonal | 18 |

:::quiz multi
Which second-order diagrams belong to the self-energy (and not to a repetition of it)?
- [x] The bubble diagram
- [x] The exchange diagram with crossed interaction lines
- [ ] Two Fock diagrams one after the other
- [x] A Fock diagram inserted in the inner line of another Fock diagram
> Two Fock parts in a row fall apart when the line between them is cut. They come from Dyson's equation for free. The nested one is irreducible, though it's included if inner lines are Hartree–Fock lines.
:::

## 5.7 Does the series converge?

Usually not. The number of diagrams grows as $n!$, and in models with bosons or in continuous space the series is **asymptotic**: the first terms improve the answer, later ones spoil it. On a lattice at finite temperature the signs cancel so well that the radius of convergence is finite, and one can go to order 10 or more (module 33). The deeper message: *which* diagrams to sum is a physical decision. Most of the famous approximations sum one *class* to all orders.

## This module on one page

- $S$-matrix, then Wick: averages become products of $G_0$.
- Only connected diagrams, each topology once.
- $\Sigma=(-1)^{n+F}2^F\sum\prod V\prod G_0$.
- First order: Hartree $+Vn$, Fock $-\sum Vf$. Second order: bubble and exchange.
- Diagrams are processes. Sum classes, not orders.

| Common mistake | Better |
|---|---|
| Counting a diagram and its mirror image twice | Same topology, once |
| Forgetting the spin factor of a loop | 2 per loop for spin-independent forces |
| Including reducible diagrams in $\Sigma$ | Cut test: one line |

## Challenge questions

**1.** Why does a closed fermion loop give a minus sign?

:::answer
Closing a loop of $m$ lines means pairing $c^\dagger_1c_1c^\dagger_2c_2\dots$ cyclically: the last annihilation operator must be moved to the front past an odd number of fermion operators. With the definition $G=-\langle Tcc^\dagger\rangle$ each loop gives a net $(-1)$. Bosons have no such sign.
:::

**2.** For a spin-polarised contact interaction all second-order terms vanish. Why?

:::answer
Two electrons with the same spin never sit at the same point. In the diagrams the bubble with $V=$ const gives $-V^2GGG$ (no spin factor) and the exchange $+V^2GGG$ with the same integrand: exact cancellation. If an approximation keeps only the bubble (as GW does) this cancellation is lost: a "self-interaction error".
:::

## Plan your project: many orders for one atom

For the Hubbard atom off half filling, $\Sigma$ is known exactly. Compute the expansion of $G(\tau)$ in powers of $U$ numerically by the determinant form of Wick's theorem and Monte Carlo-free integration in low orders, then study the convergence of the series for the density.

**Plan before you code.** For the atom $\frac{Z}{Z_0}=\sum_n\frac{(-U)^n}{n!}\int\dd\tau_1\cdots\dd\tau_n\det{}_\up\det{}_\dn$. The density of an isolated level is conserved, so $\langle n_\up(\tau_1)\cdots n_\up(\tau_n)\rangle=n_0$ for every $n\ge1$, and each determinant must equal $n_0$. So the series is $Z/Z_0=1+n_0^2(\ee^{-\beta U}-1)$. Verify this with determinants, and expand $\ln Z$ (connected diagrams).

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from math import factorial
rng = np.random.default_rng(1)

beta, eps = 2.0, -0.4                                 # one level at eps (measured from mu), two spins
n0 = 1 / (np.exp(beta * eps) + 1)

def g0(t):                                            # G0(tau) for -beta < tau < beta
    s = np.where(t > 0, -(1 - n0), n0)
    return s * np.exp(-eps * t)

def det(ts):                                          # Wick: <T n(t1) ... n(tm)> as a determinant of G0
    m = len(ts)
    d = ts[:, None] - ts[None]
    M = g0(d)
    M[np.arange(m), np.arange(m)] = n0                # equal times: normal order
    return np.linalg.det(M)

print("order   average of the determinant   expected n0 =", round(n0, 6))
for m in (1, 2, 3, 6):
    v = [det(rng.uniform(0, beta, m)) for _ in range(200)]
    print(f"{m:3d}     {np.mean(v):.6f}   spread {np.std(v):.1e}")

# Z/Z0 = sum (-U)^m/m! beta^m n0^2 (m >= 1).  ln Z holds only connected diagrams: get its coefficients
M = 14
z = np.array([1.0] + [(-beta) ** m / factorial(m) * n0**2 for m in range(1, M)])       # coefficients in U
l = np.zeros(M)                                       # ln z as a power series
for m in range(1, M):
    l[m] = z[m] - sum(k * l[k] * z[m - k] for k in range(1, m)) / m
# double occupancy = -(1/beta) d lnZ / dU
d = np.array([-(m + 1) * l[m + 1] / beta for m in range(M - 1)])
exact = lambda U: n0**2 * np.exp(-beta * U) / (1 + n0**2 * (np.exp(-beta * U) - 1))
print("\ndouble occupancy from the connected series")
print("   U    exact     order 2    order 4    order 8    order 12")
for U in (0.5, 1.0, 2.0, 3.0):
    part = [sum(d[k] * U**k for k in range(q + 1)) for q in (2, 4, 8, 12)]
    print(f"{U:5.1f}  {exact(U):.5f}  " + "  ".join(f"{p:9.5f}" for p in part))
pole = np.log(1 - 1 / n0**2 + 0j) / -beta
print(f"\nnearest singularity of the series at U = {pole:.3f}, |U| = {abs(pole):.3f}")
```

The program prints:

```text
order   average of the determinant   expected n0 = 0.689974
  1     0.689974   spread 0.0e+00
  2     0.689974   spread 0.0e+00
  3     0.689974   spread 1.9e-17
  6     0.689974   spread 5.1e-17

double occupancy from the connected series
   U    exact     order 2    order 4    order 8    order 12
  0.5  0.25053    0.23261    0.25226    0.25054    0.25053
  1.0  0.10950    0.00109    0.15037    0.11540    0.11033
  2.0  0.01637   -0.42612    0.64116    1.27471    2.28694
  3.0  0.00225   -0.80557    2.36814   19.65193  103.56397

nearest singularity of the series at U = -0.048-1.571j, |U| = 1.572
```

**Line by line.**

- `det` is the sum over all pairings: $m!$ diagrams with their signs in one determinant. Its value doesn't depend on the times, because the density of an isolated level is conserved.
- Taking the logarithm keeps only connected diagrams: the linked cluster theorem in three lines.
- For small $U$ a few orders are excellent. Beyond a certain $U$ high orders get *worse*: the series has a finite radius of convergence.
- The radius is set by a zero of $Z$ at a *complex* $U$, $\lvert U\rvert\approx1.57$ here. Physics at real $U$ is perfectly smooth. Many series can be resummed because one knows where such singularities lie.
:::

**Going further.** Use Padé approximants in $U$ to continue the series past its radius.

## The research frontier

Algorithms now sum all connected diagrams of a given order with determinants, in exponential instead of factorial time (Rossi's CDet), and reach order 10 to 12 for the Hubbard model in the thermodynamic limit.

**Read next.** Module 6: from the series to the self-energy.

## Sixteen books, one chapter

:::merge
all: Wick's theorem turns the expansion into pictures, each with a fixed value, and disconnected parts cancel.
mattuck 1:5.6; 5:5.3; 6:5.6; 9:5.4 | gives pictures and a dictionary first, a bird's-eye view, and rigorous rules later. It's the gentlest route.
fetter 3:5.1,5.2,5.3,5.4 | proves Wick's theorem and derives the rules in full.
agd 2:5.2,5.3,5.4; 3:5.4 | is compact and precise, for both zero and finite temperature.
mahan 2:5.1,5.2,5.3,5.4; 3:5.3 | is practical, with rules in a box.
bruus 12:5.4; 13:5.2,5.3,5.4,5.5 | begins with external potentials, then pair interactions: a good order for learning.
coleman 7:5.1,5.2,5.3,5.4; 8:5.4 | derives the rules with generating functionals.
altland 4:5.1,5.3,5.7 | starts with a simple integral to show why such series are asymptotic.
stefanucci 5:5.2; 7:5.3,5.4,5.5 | treats Wick's theorem as the solution of a differential equation, a most elegant view.
martin 9:5.2,5.3,5.4 | condenses all this in one chapter.
economou 12:5.3 | compares three ways to calculate the many-body function.
negele 2:5.1; 3:5.1,5.4 | gives the most careful rules for symmetry factors and Goldstone diagrams.
differ: The factor carried by a wavy line (−V, iV or V) and by a loop. Always calibrate a new book on Hartree and Fock.
:::

**Further reading on this topic**

:::books
mattuck | Chapters 4 to 6 and the appendix with the rules | The best first contact
bruus | Chapters 12 and 13 | Clean derivation at finite temperature
:::
