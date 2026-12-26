---
title: "Real-Time Dynamics: Kadanoff–Baym and GKBA"
part: Part V · Response and Non-Equilibrium
focus: ★★ Important
time: 7 h
summary: Correlated electrons after a kick. The Kadanoff–Baym equations and their cost; collision integrals and memory; energy conservation; what self-consistent approximations do well and badly after a quench; the generalised Kadanoff–Baym ansatz and linear-scaling reformulations; time-resolved photoemission; and thermalisation. Project - an interaction quench in the Hubbard dimer with full equations, GKBA and exact solution.
tag: Scenario 17. A pulse, a quench, a collision. Σ becomes a function of two times.
first: 1,2,3,5
---

Lasers change a solid within femtoseconds, faster than electrons collide. To follow what happens one needs $G(t,t')$ with *two* times: memory of everything that happened before. This module shows how the equations are solved, what they cost, and how far one can trust them.

:::start
plain: After a stone hits a wasp nest, each wasp reacts to all the others and to what it remembers of the last minute. Keeping the full history of all is expensive. Often it's enough to know where each is now, and to guess the past from known rules of flight. That is the idea of the cheaper method.
can: write the Kadanoff–Baym equations
can: explain cost and memory
can: judge a real-time simulation with conservation laws
words: Kadanoff–Baym equations, collision integral, generalised Kadanoff–Baym ansatz, quench, thermalisation, time-resolved photoemission
:::

## 28.1 The equations

Differentiating Dyson's equation on the contour with a (possibly time-dependent) mean-field Hamiltonian $h(t)$:

$$\left[\ii\partial_t-h(t)\right]G^{\lessgtr}(t,t')=\int_{t_0}^{t}\Sigma^R(t,\bar t)\,G^{\lessgtr}(\bar t,t')\,\dd\bar t+\int_{t_0}^{t'}\Sigma^{\lessgtr}(t,\bar t)\,G^A(\bar t,t')\,\dd\bar t,$$

plus a term with the imaginary track if the initial state is correlated. The right side is the **collision integral**. On the diagonal

$$\dot\rho=-\ii[h,\rho]-\left(I+I^\dagger\right),\qquad I(t)=\int_{t_0}^t\left[\Sigma^>(t,\bar t)G^<(\bar t,t)-\Sigma^<(t,\bar t)G^>(\bar t,t)\right]\dd\bar t .$$

The past matters: $\Sigma$ at time $t$ contains $G$ at all earlier $\bar t$. **Cost** $\propto N_t^3$, storage $\propto N_t^2$.

| | |
|---|---|
| **Scenario** | time-dependent fields, quenches, pump–probe |
| **Self-energies** | second Born, GW, T-matrix, Fan, with contour arguments |
| **Conserved** | particle number, energy, momentum if Φ-derivable |
| **Cheaper** | GKBA: $N_t^2$, in modern form $N_t^1$ |

:::quiz single
Doubling the simulated time in a full Kadanoff–Baym calculation costs
- [ ] twice as much
- [x] eight times as much
- [ ] four times as much
- [ ] the same
> There are $N_t^2$ time pairs, and each needs an integral over the past.
:::

## 28.2 Correlation takes time

Start with uncorrelated electrons and switch $U$ on: kinetic and interaction energy exchange until correlations have built up within $\sim\hbar/W$. Total energy after the switch stays constant, and that's the first check of any program. At short times the collision integral isn't a golden rule: energy is uncertain by $\hbar/t$, and electrons scatter "off shell". Boltzmann's equation appears only later.

:::widget kb
:::

:::exercise Early times
For any quench from a non-interacting ground state to interaction $U$ the double occupancy changes at first quadratically. Write `docc(t, U, T)` exactly from the $2\times2$ problem $H=\begin{pmatrix}0&-2T\\-2T&U\end{pmatrix}$ in the basis of module 1, starting from $(1,1)/\sqrt2$, per site ($\frac12\times$ weight of the second state).

```python starter
import numpy as np

def docc(t, U, T=1.0):
    return 0.25 * np.cos(U * t) ** 2
```

```python solution
import numpy as np

def docc(t, U, T=1.0):
    e, v = np.linalg.eigh(np.array([[0, -2 * T], [-2 * T, U]]))
    c = v.T @ np.array([1, 1]) / np.sqrt(2)
    psi = v @ (np.exp(-1j * e * t) * c)
    return 0.5 * abs(psi[1]) ** 2
```

```python tests
import numpy as np
check_close(docc(0.0, 3.0), 0.25, "start: uncorrelated")
U, w = 3.0, np.sqrt(9 + 16)
f = lambda t: 0.25 * (1 - 8 * U / w**2 * np.sin(w * t / 2) ** 2)
check_close([docc(t, U) for t in (0.3, 1.0, 2.2)], [f(t) for t in (0.3, 1.0, 2.2)], "oscillates with sqrt(U^2 + 16 T^2)", tol=1e-9)
```

**Line by line.**

- With two levels there's no relaxation, only beating. A large system has many frequencies, and the sum decays.
- Time-dependent Hartree–Fock gives a constant ¼ here: the mean field $U/2$ doesn't change. All dynamics is correlation.
:::

## 28.3 The shortcut: GKBA

Most of what we need is the density matrix $\rho(t)$. Lipavský, Špička and Velický (1986) proposed to *reconstruct* the off-diagonal parts:

$$G^<(t,t')\approx-G^R(t,t')\,\rho^<(t')+\rho^<(t)\,G^A(t,t'),$$

with $\rho^<(t)=G^<(t,t)=\ii\rho(t)$ up to the factor $\ii$, and $G^R$ from the mean field (possibly damped). Then only $\rho(t)$ has to be stored. It keeps conservation laws and causality. In a further step (Schlünzen, Joost and Bonitz, 2020) one propagates the correlation part of the two-particle density matrix together with $\rho$: cost **linear** in time (G1–G2 scheme).

:::quiz single
Full Kadanoff–Baym dynamics of small systems often damps to a steady state although the exact solution oscillates forever. Why?
- [x] Partial self-consistent summation puts in infinitely many excitations that the small system doesn't have
- [ ] Energy isn't conserved
- [ ] The time step is too large
- [ ] Rounding errors
> The self-consistent $G$ inside $\Sigma$ acts like a continuous bath. The GKBA with undamped mean-field propagators avoids this artefact, one reason for its success.
:::

## 28.4 What experiments see

Time-resolved photoemission measures, for a probe pulse with envelope $s$,

$$I(\omega,t_p)=-\ii\int\dd t\,\dd t'\,s(t-t_p)s(t'-t_p)\,\ee^{\ii\omega(t-t')}G^<(t,t') .$$

The pulse length limits energy resolution: $\Delta E\,\Delta t\gtrsim1.8$ eV fs. In metals hot electrons thermalise among themselves in 10 to 100 fs and pass energy to phonons in about 1 ps (two-temperature model with rate $\propto\lambda\langle\omega^2\rangle$). Periodic driving gives **Floquet bands**, copies shifted by $\hbar\omega$, seen on topological insulators and in graphene.

:::exercise Two temperatures
$C_e=\gamma T_e$, $C_l$ constant: $\gamma T_e\dot T_e=-g(T_e-T_l)$, $C_l\dot T_l=g(T_e-T_l)$. Write `cool(Te, Tl, t, gamma, Cl, g)` with a Runge–Kutta or small Euler integration, returning both temperatures.

```python starter
import numpy as np

def cool(Te, Tl, t, gamma, Cl, g):
    return Te * np.exp(-t), Tl
```

```python solution
import numpy as np

def cool(Te, Tl, t, gamma, Cl, g, n=20000):
    h = t / n
    f = lambda a, b: (-g * (a - b) / (gamma * a), g * (a - b) / Cl)
    for _ in range(n):
        k1 = f(Te, Tl); k2 = f(Te + h / 2 * k1[0], Tl + h / 2 * k1[1])
        Te, Tl = Te + h * k2[0], Tl + h * k2[1]
    return Te, Tl
```

```python tests
import numpy as np
ga, Cl, g = 0.1, 3000.0, 100.0
a, b = cool(2000.0, 300.0, 0.5, ga, Cl, g)
E = lambda x, y: ga * x * x / 2 + Cl * y
check_close(E(a, b), E(2000.0, 300.0), "energy is conserved", tol=1.0)
check(300 < a < 2000 and b > 300, "electrons cool, the lattice warms")
a, b = cool(2000.0, 300.0, 60.0, ga, Cl, g)
check_close(a, b, "equal in the end", tol=1e-3)
```

**Line by line.**

- While $T_e\gg T_l$ the electrons cool *linearly* in time, $\dot T_e\approx-g/\gamma$, not exponentially.
- The final temperature follows from energy conservation: $\frac\gamma2T^2+C_lT=E$.
:::

## 28.5 Thermalisation

After a quench an isolated large system usually relaxes to thermal values of all local observables. Weakly interacting systems do so in two steps: fast to a **prethermal** plateau (dephasing of quasiparticles), later by collisions to the true thermal state. Integrable (1D Hubbard) and many-body localised systems don't thermalise. Non-equilibrium DMFT found a sharp change of behaviour in the Hubbard model near $U\approx0.8W$ (Eckstein, Kollar and Werner).

:::quiz multi
Good tests for a real-time many-body program are
- [x] constant particle number
- [ ] constant kinetic energy
- [x] constant total energy when $h$ doesn't depend on time
- [x] agreement with exact dynamics for a few sites
> Kinetic and interaction energy exchange. Only the sum is conserved.
:::

:::quiz single
After a weak quench a quantity quickly reaches a plateau that isn't the thermal value. This is
- [x] prethermalisation: dephasing is fast, collisions are slow
- [ ] a violation of energy conservation
- [ ] superconductivity
- [ ] a numerical error
> True thermal equilibrium comes later, by collisions with a rate of order $U^4$ or so.
:::

## This module on one page

- KBE: two times, memory, cost $N_t^3$.
- Collision integral $=\int(\Sigma^>G^<-\Sigma^<G^>)$.
- GKBA: rebuild $G^\lessgtr(t,t')$ from $\rho$ and $G^R$. Linear cost in G1–G2 form.
- Self-consistent KBE may damp artificially in small systems.
- tr-ARPES sees $G^<(t,t')$ through a window.

| Common mistake | Better |
|---|---|
| Starting correlated dynamics from an uncorrelated state without noticing | Prepare by adiabatic switching or the imaginary track |
| Checking only the density | Check energy: it tests $\Sigma$ |

## Challenge questions

**1.** Get Fermi's golden rule from the collision integral.

:::answer
Insert free propagators $G^\lessgtr\propto\ee^{-\ii\epsilon(t-\bar t)}$ in $\Sigma^>G^<$ for second Born. The time integral $\int_{t_0}^t\ee^{\ii\Delta\epsilon(t-\bar t)}\dd\bar t+c.c.=\frac{2\sin\Delta\epsilon(t-t_0)}{\Delta\epsilon}\to2\pi\delta(\Delta\epsilon)$ for $t-t_0\gg\hbar/\Delta\epsilon$, if $\rho$ changes slowly. The products of occupations are the Boltzmann factors.
:::

**2.** Why does the memory requirement of KBE limit solids so strongly?

:::answer
With $N_t=10^4$ steps, $N_k=10^3$ and $N_b^2=100$ matrix elements: $10^{13}$ complex numbers, 160 TB. Compression of the slowly varying off-diagonal parts (hierarchical matrices, quantics tensor trains) or GKBA reduces this by orders of magnitude.
:::

## Plan your project: quench in a dimer

Half-filled Hubbard dimer, bonding ground state at $U=0$. At $t=0$ switch on $U$. Calculate the occupation of the bonding orbital $n_b(t)$ and the total energy with (a) full second-Born KBE, (b) GKBA with mean-field propagators, (c) exactly. Take $U=1$ and $U=2$.

**Plan before you code.** By symmetry $G$ is diagonal in bonding/antibonding orbitals. Instead of stepping, treat all times at once as matrices and iterate $G^R=(g^{-1}-\Sigma^R)^{-1}$ and the Keldysh equation to self-consistency.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

h, N = 0.05, 401
t = np.arange(N) * h; dt = t[:, None] - t
step = np.tril(np.ones((N, N))) - 0.5 * np.eye(N)
eps = np.array([-1.0, 1.0])                                      # bonding, antibonding (mean field U/2 dropped)
gR = [-1j * step * np.exp(-1j * e * dt) for e in eps]
one = np.eye(N)
w = np.full(N, h); w[0] = h / 2

def born(Gl, Gg, U):                                             # Sigma^< and Sigma^> of second Born in both orbitals
    site = lambda G: ((G[0] + G[1]) / 2, (G[0] - G[1]) / 2)      # equal sites, different sites
    (l0, l1), (g0, g1) = site(Gl), site(Gg)
    Sl = [U**2 * l * l * (-g.conj()) for l, g in ((l0, g0), (l1, g1))]     # G^>(t',t) = -[G^>(t,t')]^* (scalar, symmetric)
    Sg = [U**2 * g * g * (-l.conj()) for l, g in ((l0, g0), (l1, g1))]
    return [Sl[0] + Sl[1], Sl[0] - Sl[1]], [Sg[0] + Sg[1], Sg[0] - Sg[1]]

def collision(Sl, Sg, Gl, Gg):                                   # I(t) = int_0^t [S^>(t,s) G^<(s,t) - S^<(t,s) G^>(s,t)] ds
    X = Sg * Gl.T - Sl * Gg.T
    X = np.tril(X) * h; X -= 0.5 * np.diag(np.diag(X)); X[:, 0] -= 0.5 * X[:, 0]
    X[0] = 0
    return X.sum(1)

def energy(rho, Gl, Gg, U):                                      # kinetic + correlation energy from the collision integral
    Sl, Sg = born(Gl, Gg, U)
    Ec = sum((-1j * collision(Sl[a], Sg[a], Gl[a], Gg[a])).real for a in (0, 1))
    return 2 * sum(e * r for e, r in zip(eps, rho)) + Ec

def kbe(U, loops=80):                                            # all times at once, iterated to self-consistency
    n0 = [1.0, 0.0]
    Gl = [1j * n * np.exp(-1j * e * dt) for n, e in zip(n0, eps)]
    Gg = [-1j * (1 - n) * np.exp(-1j * e * dt) for n, e in zip(n0, eps)]
    for _ in range(loops):
        Sl, Sg = born(Gl, Gg, U); change = 0
        for a in (0, 1):
            SR = step * (Sg[a] - Sl[a])
            GR = np.linalg.solve(one - (gR[a] * h) @ (SR * h), gR[a])
            p = GR[:, 0] * 1j; p[0] = 1.0                         # propagation from t0: i G^R(t, 0)
            L = 1j * n0[a] * np.outer(p, p.conj()) + (GR * w) @ Sl[a] @ (GR * w).conj().T
            G_ = -1j * (1 - n0[a]) * np.outer(p, p.conj()) + (GR * w) @ Sg[a] @ (GR * w).conj().T
            change = max(change, abs(L - Gl[a]).max())
            Gl[a], Gg[a] = 0.5 * Gl[a] + 0.5 * L, 0.5 * Gg[a] + 0.5 * G_
        if change < 1e-8: break
    rho = [(-1j * np.diag(g)).real for g in Gl]
    return rho, energy(rho, Gl, Gg, U)

def gkba(U):                                                     # time stepping: only the occupations are stored
    rho = [np.ones(N), np.zeros(N)]
    def rate(n):                                                 # d rho/dt at t_n from the history up to n
        s = np.arange(n + 1)
        ph = [np.exp(-1j * e * (t[n] - t[s])) for e in eps]
        Gl = [1j * rho[a][s] * ph[a] for a in (0, 1)]; Gg = [-1j * (1 - rho[a][s]) * ph[a] for a in (0, 1)]
        Sl, Sg = born(Gl, Gg, U)
        v = np.full(n + 1, h); v[[0, -1]] = h / 2
        if n == 0: v[:] = 0
        return [-2 * np.sum(v * (-Sg[a] * Gl[a].conj() + Sl[a] * Gg[a].conj())).real for a in (0, 1)]
    for n in range(N - 1):
        k1 = rate(n)
        for a in (0, 1): rho[a][n + 1] = rho[a][n] + h * k1[a]
        for _ in range(2):                                       # corrector
            k2 = rate(n + 1)
            for a in (0, 1): rho[a][n + 1] = rho[a][n] + h / 2 * (k1[a] + k2[a])
    full = [np.where(dt >= 0, r[None, :], r[:, None]) for r in rho]      # occupation at the earlier time
    Gl = [1j * R * np.exp(-1j * e * dt) for R, e in zip(full, eps)]
    Gg = [-1j * (1 - R) * np.exp(-1j * e * dt) for R, e in zip(full, eps)]
    return rho, energy(rho, Gl, Gg, U)

def exact(U):
    e, v = np.linalg.eigh(np.array([[0, -2.0], [-2.0, U]]))
    c = v.T @ np.array([1, 1]) / np.sqrt(2)
    psi = v @ (np.exp(-1j * np.outer(e, t)) * c[:, None])
    s = 2 * (psi[0].conj() * psi[1]).real                          # kinetic energy = -2 s
    return (1 + s) / 2, -2 * s

for U in (1.0, 2.0):
    nb, _ = exact(U)
    a, Ea = kbe(U); b, Eb = gkba(U)
    print(f"U = {U}:   t     exact n_b    KBE       GKBA       total energy: KBE      GKBA")
    for T in (0, 0.5, 1, 2, 4, 8, 14, 20):
        i = round(T / h)
        print(f"        {T:5.1f}    {nb[i]:.4f}    {a[0][i]:.4f}    {b[0][i]:.4f}                    {Ea[i]:+.4f}   {Eb[i]:+.4f}")
    late = t > 10
    print(f"        size of the oscillation for t > 10: exact {np.ptp(nb[late]):.3f}, KBE {np.ptp(a[0][late]):.3f}, GKBA {np.ptp(b[0][late]):.3f}")
```

The program prints:

```text
U = 1.0:   t     exact n_b    KBE       GKBA       total energy: KBE      GKBA
          0.0    1.0000    1.0000    1.0000                    -1.9999   -2.0000
          0.5    0.9567    0.9594    0.9579                    -2.0000   -2.0008
          1.0    0.9542    0.9662    0.9592                    -1.9999   -2.0007
          2.0    0.9593    0.9551    0.9567                    -2.0001   -2.0008
          4.0    0.9498    0.9810    0.9617                    -1.9997   -2.0007
          8.0    0.9706    0.9692    0.9524                    -2.0000   -2.0009
         14.0    0.9819    0.9808    0.9489                    -1.9999   -2.0009
         20.0    0.9915    0.9695    0.9464                    -2.0001   -2.0010
        size of the oscillation for t > 10: exact 0.059, KBE 0.018, GKBA 0.055
U = 2.0:   t     exact n_b    KBE       GKBA       total energy: KBE      GKBA
          0.0    1.0000    1.0000    1.0000                    -1.9997   -2.0000
          0.5    0.8383    0.8708    0.8507                    -2.0000   -2.0044
          1.0    0.8762    0.9366    0.9105                    -1.9986   -2.0028
          2.0    0.8113    0.8981    0.8253                    -1.9996   -2.0050
          4.0    0.9573    0.9127    0.9999                    -2.0002   -2.0000
          8.0    0.8656    0.9248    0.9996                    -2.0002   -2.0000
         14.0    0.9975    0.9221    0.8265                    -2.0003   -2.0050
         20.0    0.9093    0.9223    0.9973                    -2.0003   -2.0001
        size of the oscillation for t > 10: exact 0.200, KBE 0.002, GKBA 0.175
```

**Line by line.**

- `born` uses that $\Sigma$ is a product in site space, and transforms back to orbitals.
- `kbe` iterates the full two-time equations. The first term of `L` is the memory of the initial state, carried by $\ii G^R(t,0)$.
- In `gkba` the full $G^\lessgtr(t,t')$ is replaced by the occupation at the earlier time times a mean-field phase. Only $\rho$ is stored, and one can step forward in time.
- At early times all three agree. Later the exact solution keeps beating with constant amplitude. Full KBE damps the oscillation (the artefact of the quiz), more at larger $U$. GKBA keeps oscillating.
- Total energy stays constant in both schemes, within the accuracy of the time step, though the occupation is wrong: conservation laws are necessary, not sufficient.
:::

**Going further.** Add two bath sites and see that the artefact becomes harmless in larger systems.

## The research frontier

Linear-scaling GW and Fan–Migdal dynamics (G1–G2 schemes), NESSi-type libraries for non-equilibrium DMFT, and tensor-train compression push real-time many-body theory towards picoseconds and real materials.

**Read next.** Part VI: fields, bosons and renormalisation.

## Sixteen books, one chapter

:::merge
all: Equations of motion for G^< and G^> with memory describe how correlated systems evolve in time.
stefanucci 3:28.1; 9:28.1,28.2,28.3; 15:28.2; 16:28.4 | derives, solves and tests these equations with many numerical examples. It's the main source.
altland 11:28.5; 12:28.5 | develops kinetic equations and driven systems.
mahan 8:28.1 | arrives at quantum Boltzmann equations.
economou 2:28.1 | gives the time-dependent one-particle basis.
martin 21:28.1 | points to extensions of GW and DMFT out of equilibrium.
bruus 5:28.1; 15:28.5 | links Heisenberg's equations with the Boltzmann equation.
kadanoff 9:28.1; 10:28.5 | contains the equations that carry the authors' names, and follows them to sound waves.
differ: Kadanoff and Baym use g^< = 2πδ·f without i. Check n = −i G^<(t, t).
:::

**Further reading on this topic**

:::books
stefanucci | Chapter 9 | The equations and their solution
aoki | The review | Non-equilibrium DMFT
:::
