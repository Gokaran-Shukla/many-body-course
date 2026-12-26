---
title: "Monte Carlo and Numerically Exact Methods"
part: Part VII · Computing
focus: ★★ Important
time: 8 h
summary: Sampling what cannot be summed. Markov chains and errors; variational and projector Monte Carlo in brief; path integrals for bosons; auxiliary-field methods; the fermion sign problem; continuous-time impurity solvers; diagrammatic Monte Carlo for the self-energy; wave-function and tensor-network methods; and benchmarking. Project - a continuous-time solver for an impurity checked against exact diagonalisation.
tag: Add up diagrams by throwing dice, with error bars you can trust.
first: 1,2,3,5
---

Approximations choose diagrams. Monte Carlo sums them *all*, statistically. Where it works it gives numbers with error bars and is the judge of everything else in this course. Where it fails, the reason has a name: the sign problem.

:::start
plain: To find the average depth of a lake you don't have to drain it. Take soundings at random places. A thousand are enough for a good value, and you can say how good. If depth could also be negative and everything nearly cancelled, you would need a million.
can: write a Metropolis program with honest error bars
can: explain the sign problem
can: sample a perturbation series
words: Markov chain, Metropolis algorithm, autocorrelation, sign problem, continuous-time quantum Monte Carlo, diagrammatic Monte Carlo, variational Monte Carlo, tensor network
:::

## 33.1 Sampling

To compute $\langle A\rangle=\frac{\sum_xW(x)A(x)}{\sum_xW(x)}$ with $W\ge0$ walk through configurations: propose $x\to x'$, accept with probability $\min\left[1,\frac{W(x')}{W(x)}\frac{P(x'\to x)}{P(x\to x')}\right]$ (Metropolis–Hastings). Averages converge as $\frac{\sigma}{\sqrt{N/2\tau_{ac}}}$: neighbouring samples are correlated over $\tau_{ac}$ steps. **Binning** finds the true error: average blocks of growing length until the error estimate stops growing.

:::exercise Honest errors
Write `binning(x)` that returns the error of the mean for block lengths $1,2,4,\dots$ as long as at least 32 blocks remain.

```python starter
import numpy as np

def binning(x):
    return [np.std(x) / np.sqrt(len(x))]
```

```python solution
import numpy as np

def binning(x):
    x = np.asarray(x, float); out = []
    while len(x) >= 32:
        out.append(np.std(x, ddof=1) / np.sqrt(len(x)))
        x = x[: len(x) // 2 * 2].reshape(-1, 2).mean(1)
    return out
```

```python tests
import numpy as np
rng = np.random.default_rng(0)
a = 0.95; n = 2**17
x = np.zeros(n); r = rng.normal(size=n)
for i in range(1, n): x[i] = a * x[i - 1] + r[i]
e = binning(x)
true = 1 / (1 - a) / np.sqrt(n)
check(e[0] < 0.25 * true, "the naive error is far too small")
check_close(np.mean(e[8:11]) / true, 1.0, "after binning it is right", tol=0.15)
```

**Line by line.**

- For the chain $x_i=ax_{i-1}+r_i$ the correlation time is known, so the true error is too.
- Naive errors here are more than six times too small. Published wrong "3σ effects" often have this reason.
:::

## 33.2 The family

| Method | Samples | Gives | Limit |
|---|---|---|---|
| Variational MC | $\lvert\Psi_T(\mathbf R)\rvert^2$ | energy of a trial function | quality of $\Psi_T$ |
| Diffusion MC | imaginary-time projection | ground-state energy | fixed nodes for fermions |
| Path-integral MC | world lines of bosons | exact thermodynamics of helium | fermions |
| Auxiliary-field / determinantal MC | fields $\varphi(\tau)$ (module 29) | lattice models at $T>0$ | sign away from half filling |
| CT-INT, CT-HYB, CT-AUX | diagrams of an impurity | $G(\tau)$ and Σ for DMFT | sign for complex baths |
| Diagrammatic MC | connected diagrams of Σ | thermodynamic limit | convergence of the series |

The correlation energy of the electron gas behind *every* density functional comes from diffusion Monte Carlo (Ceperley and Alder, 1980).

## 33.3 The sign problem

For fermions $W$ may be negative. Sample $|W|$ and measure the sign: $\langle A\rangle=\frac{\langle A\,\mathrm{sgn}\rangle}{\langle\mathrm{sgn}\rangle}$ with

$$\langle\mathrm{sgn}\rangle=\frac{Z}{Z_{|W|}}=\ee^{-\beta N\Delta f}:$$

exponentially small in volume and inverse temperature, while the noise stays of order one. A general cure would solve NP-hard problems (Troyer and Wiese). Special symmetries avoid it: half-filled bipartite Hubbard model, attractive Hubbard model with equal spins, single-orbital impurities.

:::widget sign
:::

:::exercise Feel the sign
The integral $Z=\int\ee^{-x^2/2}\cos(kx)\,\dd x$ relative to $\int\ee^{-x^2/2}\dd x$ is $\ee^{-k^2/2}$. Write `samples_needed(k, rel)`: number of independent samples for a relative error `rel`, using the variance $\frac{1+\ee^{-2k^2}}2-\ee^{-k^2}$ of $\cos kx$.

```python starter
import numpy as np

def samples_needed(k, rel):
    return 1 / rel**2
```

```python solution
import numpy as np

def samples_needed(k, rel):
    s = np.exp(-k * k / 2)
    var = (1 + np.exp(-2 * k * k)) / 2 - s * s
    return var / (rel * s) ** 2
```

```python tests
import numpy as np
rng = np.random.default_rng(1)
n = int(samples_needed(1.5, 0.02))
v = [np.mean(np.cos(1.5 * rng.normal(size=n))) for _ in range(400)]
check_close(np.std(v) / np.exp(-1.125), 0.02, "relative error as predicted", tol=2e-3)
check(samples_needed(5.0, 0.01) > 1e14, "k = 5: hopeless")
```

**Line by line.**

- The cost grows as $\ee^{k^2}$: the square of the inverse average sign. $k^2$ plays the role of $\beta N$.
:::

:::quiz single
A simulation has average sign 0.01 at $\beta=5$. At $\beta=10$ for the same system expect about
- [ ] 0.02
- [ ] 0.005
- [x] 0.0001
- [ ] 0.01
> The sign falls exponentially with β, so doubling β squares it. The effort grows by $10^4$.
:::

## 33.4 Continuous time

Expand $Z$ of an impurity in powers of $U$ (CT-INT, Rubtsov) or of the hybridisation (CT-HYB, Werner and Millis) and sample *order and times*. For CT-INT

$$\frac Z{Z_0}=\sum_k\frac{(-U)^k}{k!}\int\dd\tau_1\cdots\dd\tau_k\ \det D_\up\det D_\dn ,$$

where $D$ is the matrix of module 5. All $(k!)^2$ diagrams of one configuration are summed by determinants, which removes most of the sign problem. Mean order $\langle k\rangle=\beta U\langle n_\up n_\dn\rangle$ (with shifts): interaction energy for free. No time grid, so no discretisation error.

:::quiz single
In interaction-expansion Monte Carlo the average order is 40 at $\beta=10$. At $\beta=20$ it will be about
- [ ] 40
- [x] 80
- [ ] 1600
- [ ] 20
> The order is proportional to β times the interaction energy.
:::

## 33.5 Diagrammatic Monte Carlo

Sample the *connected* (or skeleton) diagrams of $\Sigma(\mathbf k,\ii\omega)$ directly in the infinite system. Diagram topology, momenta and times are the configuration. The sign problem isn't in the volume but in the number of diagrams: alternating signs help convergence and hurt statistics. **CDet** (Rossi) sums all connected topologies of order $n$ in $3^n$ steps, and reaches order 10 to 12. Results: unitary Fermi gas in agreement with cold-atom experiments, electron gas quasiparticle mass, the pseudogap onset in the 2D Hubbard model.

:::quiz single
A series for $\Sigma$ in $U$ converges for $|U|<3t$. How can one still get results at $U=5t$?
- [ ] By lowering $T$
- [x] By resummation: Padé or conformal maps, or a better starting point (shifted chemical potential, dressed lines)
- [ ] By more samples
- [ ] Not at all
> The singularity lies at complex or negative $U$ (module 5). Moving it away by a change of variables or of the reference system extends the range. One must check independence of the choice, since dressed skeleton series can converge to a *wrong* answer.
:::

## 33.6 Wave functions and tensors

**Density-matrix renormalisation** and matrix product states: essentially exact in one dimension and on cylinders of width 6 to 12; real-time evolution gives $A(k,\omega)$ limited by entanglement growth. **Projected entangled pair states** work directly in 2D. **Neural quantum states** optimise energies with variational Monte Carlo and compete with the best methods for frustrated spins and molecules.

:::quiz multi
Which statements about benchmarks are right?
- [x] Agreement of two methods with *different* errors is strong evidence
- [ ] The method with the lowest energy always has the best spectra
- [x] Cold-atom experiments serve as benchmarks for the Hubbard model
- [x] Finite-size and Trotter errors must be extrapolated before comparing
> A variational energy is second order in the error of the wave function. Correlations and spectra are first order.
:::

## This module on one page

- Metropolis + binning: averages with honest errors.
- Sign problem: $\langle\mathrm{sgn}\rangle\sim\ee^{-\beta N\Delta f}$.
- CT-INT and CT-HYB: exact impurity solvers, determinants sum the diagrams.
- Diagrammatic MC: Σ in the infinite system, order by order.
- DMRG for chains and strips.

| Common mistake | Better |
|---|---|
| Error bars without binning | Blocks longer than the correlation time |
| "Numerically exact" at one size and one $\Delta\tau$ | Extrapolate |

## Challenge questions

**1.** Why does the attractive Hubbard model have no sign problem at any filling?

:::answer
Decouple in the charge channel: the field couples equally to both spins, so $\det_\up=\det_\dn$ and the weight is a square, $\det^2\ge0$. For repulsion with a spin field at half filling particle–hole symmetry gives $\det_\dn\propto\det_\up$ up to a positive factor. Away from it the two differ.
:::

**2.** Why does the hybridisation expansion need *lower* order at stronger coupling?

:::answer
The mean order of CT-HYB is $\beta$ times the kinetic (hybridisation) energy, which decreases when $U$ localises electrons. CT-INT's order grows like $\beta U$. Matrices of size $k$ cost $k^3$. So near the Mott transition CT-HYB wins, for large clusters at moderate $U$ CT-INT or CT-AUX.
:::

## Plan your project: an impurity solver

Write CT-INT for the symmetric Anderson model with two bath levels at $\pm0.8$, $V=0.6$, $U=3$, $\beta=5$. Compute double occupancy, mean order, average sign and $G(\tau)$, and compare with exact diagonalisation.

**Plan before you code.** Interaction $U(n_\up-\alpha_\up)(n_\dn-\alpha_\dn)$ with $\alpha_{\up,\dn}=\frac12\pm s(\frac12+\delta)$, $s=\pm1$ random, to avoid signs. $D_\sigma$: off-diagonal $g_0(\tau_i-\tau_j)$, diagonal $n_0-\alpha_\sigma(s_i)$ with $n_0=\frac12$. Insert or remove one vertex: ratio $\frac{-\beta U}{k+1}\frac{\det D'}{\det D}$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb
rng = np.random.default_rng(5)

beta, U, V, eb, delta = 5.0, 3.0, 0.6, 0.8, 0.02
h = np.array([[0, V, V], [V, eb, 0], [V, 0, -eb]])
e, v = np.linalg.eigh(h)

def g0(t):                                                        # G0(tau) of the impurity site, -beta < tau < beta
    t = np.asarray(t, float); s = np.where(t < 0, -1.0, 1.0); t = np.where(t < 0, t + beta, t)
    return s * -(v[0] ** 2 * np.exp(-np.multiply.outer(t, e)) / (1 + np.exp(-beta * e))).sum(-1)

def matrix(ts, ss, spin):
    k = len(ts)
    D = g0(ts[:, None] - ts[None]) if k else np.zeros((0, 0))
    a = 0.5 + spin * ss * (0.5 + delta)
    D[np.arange(k), np.arange(k)] = 0.5 - a                       # density minus shift
    return D

grid = np.linspace(0, beta, 21)
def measure(ts, inv):                                             # G(tau) = g0 - sum g0(tau - ti) M_ij g0(tj)
    g = g0(grid); g[-1] = -0.5
    if len(ts):
        L = g0(grid[:, None] - ts[None])
        for M in inv: g = g - 0.5 * (L @ M @ g0(ts))
    return g

ts, ss = np.zeros(0), np.zeros(0)
dets = [1.0, 1.0]; sign = 1.0
orders, signs, Gs = [], [], []
for step in range(120000):
    k = len(ts)
    if rng.random() < 0.5:                                        # insert a vertex
        t2, s2 = np.append(ts, rng.random() * beta), np.append(ss, rng.choice([-1.0, 1.0])); f = -beta * U / (k + 1)
    elif k:                                                       # remove one
        i = rng.integers(k); t2, s2 = np.delete(ts, i), np.delete(ss, i); f = -k / (beta * U)
    else:
        continue
    d2 = [np.linalg.det(matrix(t2, s2, s)) if len(t2) else 1.0 for s in (1, -1)]
    r = f * d2[0] * d2[1] / (dets[0] * dets[1])
    if rng.random() < abs(r):
        ts, ss, dets = t2, s2, d2
        sign *= np.sign(r)
    if step > 5000 and step % 10 == 0:
        orders.append(len(ts)); signs.append(sign)
        Gs.append(measure(ts, [np.linalg.inv(matrix(ts, ss, s)) for s in (1, -1)] if len(ts) else []))

orders, signs, Gs = np.array(orders, float), np.array(signs), np.array(Gs)
def bins(x, n=40):
    b = x[: len(x) // n * n].reshape(n, -1, *x.shape[1:]).mean(1)
    return b.mean(0), b.std(0, ddof=1) / np.sqrt(n)

c = mb.fock(6)                                                    # exact diagonalisation: 3 orbitals x 2 spins
n = [x.T @ x for x in c]
H = sum(h[i, j] * c[s + i].T @ c[s + j] for s in (0, 3) for i in range(3) for j in range(3))
H = H + U * (n[0] - 0.5 * np.eye(64)) @ (n[3] - 0.5 * np.eye(64))
E, W = np.linalg.eigh(H); p = np.exp(-beta * (E - E[0])); p /= p.sum()
docc = np.sum(p * np.einsum("ia,ij,ja->a", W, n[0] @ n[3], W))
m = (W.T @ c[0] @ W) ** 2
Gex = -np.array([np.sum(p[:, None] * m * np.exp(-t * (E[None] - E[:, None]))) for t in grid])

k, dk = bins(orders)
# <k> = -beta U < (n_up - a_up)(n_dn - a_dn) > = beta U [ (1/2 + delta)^2 - < (n_up-1/2)(n_dn-1/2) > ]
d = 0.25 + (0.5 + delta) ** 2 - k / (beta * U)
print(f"average sign {signs.mean():.4f},  mean order {k:.3f} +- {dk:.3f}")
print(f"double occupancy: Monte Carlo {d:.4f} +- {dk/beta/U:.4f},  exact {docc:.4f},  uncorrelated 0.25")
g, dg = bins(Gs)
print("  tau    G(tau) Monte Carlo      exact      G0")
for i in range(0, 11, 2):
    print(f" {grid[i]:5.2f}   {g[i]:8.4f} +- {dg[i]:.4f}   {Gex[i]:8.4f}   {g0(max(grid[i],1e-12)):8.4f}")
wn = mb.matsubara(beta, 3)
def to_iw(y):                                                     # smooth interpolation of G - G0 on the coarse grid
    x = np.linspace(0, beta, 2001); f = np.interp(x, grid, y)
    return mb.tau_to_iw(f, beta, 3)
G0w = np.array([np.sum(v[0] ** 2 / (1j * q - e)) for q in wn])
dG = to_iw(g - np.where(np.arange(21) == 20, -0.5, g0(np.minimum(grid, beta - 1e-12))))
S = 1 / G0w - 1 / (G0w + dG)
Gx = np.array([np.sum((p[:, None] + p[None]) * m / (1j * q - (E[None] - E[:, None]))) for q in wn])
print("Im Sigma(i w_n): Monte Carlo", np.round(S.imag, 3), " exact", np.round((1 / G0w - 1 / Gx).imag, 3))
```

The program prints:

```text
average sign 1.0000,  mean order 6.544 +- 0.065
double occupancy: Monte Carlo 0.0841 +- 0.0043,  exact 0.0864,  uncorrelated 0.25
  tau    G(tau) Monte Carlo      exact      G0
  0.00    -0.5000 +- 0.0000    -0.5000    -0.5000
  0.50    -0.2779 +- 0.0062    -0.2778    -0.3840
  1.00    -0.1890 +- 0.0056    -0.1910    -0.3200
  1.50    -0.1511 +- 0.0052    -0.1537    -0.2856
  2.00    -0.1425 +- 0.0072    -0.1375    -0.2689
  2.50    -0.1346 +- 0.0056    -0.1329    -0.2639
Im Sigma(i w_n): Monte Carlo [-0.793 -0.685 -0.471]  exact [-0.813 -0.69  -0.548]
```

**Line by line.**

- `matrix` is Wick's determinant for a set of vertices. The shifts $\alpha$ make $\det_\up\det_\dn(-U)^k$ positive: the average sign is 1.
- Insertion and removal change the order $k$ by one. The factors $\frac{\beta U}{k+1}$ and $\frac{k}{\beta U}$ come from the measure $\frac{\dd\tau^k}{k!}$ and the proposal probabilities.
- The mean order gives the interaction energy, without any other measurement.
- `measure` adds the correction to $G_0$ from each configuration. Averaging it gives $G$, and Dyson's equation gives $\Sigma$.
- All results agree with exact diagonalisation within the error bars (binned over 40 blocks). $\Sigma$ has a larger relative error than $G$, the usual price of inverting noisy data.
- For real applications use fast updates of the inverse matrices ($k^2$ instead of $k^3$).
:::

**Going further.** Put this solver into the DMFT loop of module 21 and compare with IPT.

## The research frontier

Real-time and steady-state diagrammatic methods ("inchworm", tensor cross interpolation) avoid the dynamical sign problem and give spectra without continuation. Generative models propose better Monte Carlo moves.

**Read next.** Module 34: put all methods side by side.

## Sixteen books, one chapter

:::merge
all: Stochastic sampling gives numbers with error bars where no approximation is under control.
martin 22:33.1; 23:33.2; 24:33.2,33.3; 25:33.2; 18:33.4 | has four chapters by one of the inventors of the methods, plus impurity solvers. It's the main source.
fetter 11:33.2 | describes the nuclear-matter problem that motivated many of these methods.
mahan 5:33.2 | uses Monte Carlo energies for the electron gas.
coleman 12:33.3 | shows where fermion signs come from in path integrals.
altland 3:33.3 | does the same with emphasis on the action.
mattuck 6:33.5 | asks which diagrams to sum: compare with summing all.
negele 8:33.1,33.2 | is a thorough early treatment of quantum Monte Carlo.
differ: "Exact" may mean exact up to statistics, or up to fixed nodes. Read the small print.
:::

**Further reading on this topic**

:::books
gull | The review | Continuous-time solvers
kozik | The paper | Diagrammatic Monte Carlo against experiment
:::
