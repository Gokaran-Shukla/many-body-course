---
title: "Which Self-Energy When?"
part: Part VII · Computing
focus: ★★★ Core
time: 8 h
summary: The whole course on one table and in one program. A decision guide; the same small system treated with nine approximations; dense and dilute, weak and strong; how errors cancel or add; combining self-energies without double counting; how to defend a choice in a paper; and a plan for your own problem. Project - a scoreboard of approximations against the exact answer.
tag: Look at the physics first, then choose the diagrams. And check the choice.
first: 1,2,3,4
---

You have met more than a dozen self-energies. This last module puts them on the same footing: a guide for choosing, and a contest in which all of them calculate the same system, with the exact result as referee.

:::start
plain: A carpenter doesn't ask which tool is best. He asks what the wood is like and what the joint must carry. Then the choice is easy, and he still tests the joint before anyone sits on the chair.
can: choose an approximation from the physics of a problem
can: compare methods quantitatively
can: avoid double counting
words: double counting, conserving approximation
:::

## 34.1 Five questions

1. **Who scatters the electron?** Lead, impurity, phonon, plasmon, spin fluctuation, another electron, condensate.
2. **How strong and how long-ranged is the force?** $U/W$, $r_s$, $\lambda$, $\alpha$, $k_Fa$.
3. **How dense is the system?** Few particles or holes → ladders. Many → bubbles. Half filling with strong $U$ → local physics.
4. **What dimension, how close to order?** Low dimension and long correlation length → momentum dependence.
5. **What do you want to know?** Energy, gap, line width, satellite, current, real-time dynamics.

:::widget chooser
:::

| Situation | First choice | Then |
|---|---|---|
| Electrode, bath | $VgV^\dagger$ (7) | – |
| Dirt, alloy | Born, T-matrix, CPA (8) | supercells |
| Semiconductor gap | $G_0W_0$ (12) | QS$GW$, + phonons (16) |
| Optical absorption | GW + BSE (15) | dynamic kernel |
| Metal near $E_F$ with phonons | Migdal (16) | + impurities, + $e$–$e$ |
| One electron in polar crystal | cumulant, momentum average (17) | diagrammatic MC |
| Low density, strong short range | T-matrix (13) | – |
| Near magnetism | FLEX, TPSC (14) | DΓA (22) |
| Open $d$ or $f$ shell | DFT + DMFT (21, 32) | GW + DMFT |
| Localised $f$ shell | Hubbard I (23) | DMFT |
| Magnetic impurity, dot | NRG (20) | CT-QMC (33) |
| Chain, wire | bosonisation, DMRG (24, 33) | – |
| Superconductor | Eliashberg (18) | + spin fluctuations |
| Current with vibrations | SCBA-NEGF (27) | |
| After a pulse | GKBA or KBE (28) | non-equilibrium DMFT |

## 34.2 The contest

The Hubbard ring with four sites is exactly solvable at any temperature, and has everything: hopping, interaction, density as a parameter. In the project nine self-energies compete at half filling and at low density. What you'll see (try to predict first!):

- At $U\ll W$ all methods beyond Hartree–Fock agree to leading order, *if* they contain second order correctly. GW with spin-independent $W$ doesn't: self-screening.
- At half filling bare second order beats self-consistent second order at every $U$, by cancellation of what both leave out.
- At low density the particle–particle T-matrix wins at any $U$.
- FLEX is made for nested systems near half filling, and fails in the dilute case, where nothing fluctuates magnetically.

:::quiz single
At low density and $U=8t$ second-order perturbation theory gives a self-energy almost twice too large. Why does the T-matrix repair it?
- [ ] It adds exchange
- [x] Two electrons that meet keep apart after the first collisions; repeated scattering replaces $U^2$ by $U\cdot T$ with $|T|<U$
- [ ] It includes screening by many others
- [ ] By self-consistency
> The effective interaction saturates at about the bandwidth. In low density only ladders contribute at leading order.
:::

## 34.3 Adding self-energies

Independent mechanisms add: $\Sigma=\Sigma_{\rm lead}+\Sigma_{\rm imp}+\Sigma_{\rm ph}+\Sigma_{ee}$. Rules:

- **Count each diagram once.** GW and T-matrix share the second-order bubble; FLEX subtracts it. DFT contains static correlation; subtract $v_{xc}$ or a double-counting term.
- **Interference** between mechanisms means crossed diagrams with two kinds of lines. Often small ($1/k_F\ell$, $\omega_D/E_F$), but not always (Altshuler–Aronov corrections: disorder × Coulomb).
- **Matthiessen's rule** for resistivities is this additivity, and fails like it.
- Use the *same* $G$ in all parts if conservation matters.

:::exercise Add without double counting
Given arrays of Matsubara-axis values for $\Sigma^{GW}$, $\Sigma^{T}$ and second order $\Sigma^{(2)}$ in one common $G$, write `combine(gw, tm, second)` for the sum "GW + T-matrix". Then `matthiessen(rhos)`.

```python starter
def combine(gw, tm, second):
    return gw + tm

def matthiessen(rhos):
    return max(rhos)
```

```python solution
def combine(gw, tm, second):
    return gw + tm - second

def matthiessen(rhos):
    return sum(rhos)
```

```python tests
import numpy as np
U, x = 0.01, 0.7
geo = lambda s: U**2 * x / (1 - s * U * x)              # model series that share the leading term U^2 x
r = combine(geo(1), geo(-1), U**2 * x)
check_close(r / (U**2 * x), 1.0, "weak coupling: second order once, not twice", tol=1e-3)
check_close(matthiessen([1.0, 2.5]), 3.5, "scattering rates add")
```

**Line by line.**

- Both series start with the same diagram. This is the simplest case of the general rule: draw the lowest diagrams of each part and look for equal ones.
:::

:::quiz single
You add a GW self-energy and a T-matrix self-energy. What must you subtract?
- [ ] Nothing
- [ ] The Hartree term twice
- [x] The second-order diagram they share
- [ ] The bare Coulomb force
> Rings and ladders begin with the same diagram.
:::

## 34.4 Defend your choice

A good paper or thesis answers: Which diagrams, in words? Why are the others small *here* (a number, not a hope)? Bare or self-consistent, and is it conserving? Which of the six tests of module 6 were made? Which exactly solvable limit or independent method agrees? What would change your conclusion?

:::quiz multi
A referee doubts your GW calculation for a Mott insulator with a magnetic ground state. Which arguments are sound?
- [x] The gap depends weakly on the starting functional (you tried three)
- [x] The calculation starts from the magnetic state, where the gap already exists at mean-field level
- [x] A DMFT calculation in the paramagnetic phase gives a similar gap
- [ ] GW is a many-body theory, therefore includes everything
> In the ordered state the pole of Σ is produced by broken symmetry, and GW adds screening. In the paramagnetic phase GW would give a metal.
:::

## 34.5 Your own problem

1. Write the Hamiltonian and its three largest energies.
2. Draw the scattering process. Write its Σ from the rules of module 5.
3. Evaluate it for the smallest model that contains the effect (a dimer, a chain, one $\mathbf k$ point).
4. Test: causality, Kramers–Kronig, tail, sum rule, conservation, limit.
5. Compare with an exact small cluster.
6. Only then turn to the real material.

:::exercise Six tests in one function
Write `health(w, S, tail1)` for a retarded $\Sigma(\omega)$ on an even grid (static part removed) that returns a list of names of failed tests among `"causality"`, `"kramers-kronig"`, `"tail"` (area of $-\Im\Sigma/\pi$ equals `tail1` within 5 %).

```python starter
import numpy as np, mb

def health(w, S, tail1):
    return []
```

```python solution
import numpy as np, mb

def health(w, S, tail1):
    bad = []
    if np.max(S.imag) > 1e-6:
        bad.append("causality")
    r = mb.kk_real(w, S.imag)
    m = abs(w) < 0.3 * abs(w).max()
    if np.max(abs(r - S.real)[m]) > 0.05 * np.max(abs(S)):
        bad.append("kramers-kronig")
    if abs(-np.sum(S.imag) * (w[1] - w[0]) / np.pi - tail1) > 0.05 * abs(tail1):
        bad.append("tail")
    return bad
```

```python tests
import numpy as np
w = np.linspace(-40, 40, 2001)
S = 0.5 / (w - 1 + 0.5j) + 0.5 / (w + 1 + 0.5j)
check(health(w, S, 1.0) == [], "a healthy self-energy")
check("causality" in health(w, S.conj(), 1.0), "advanced instead of retarded")
check("kramers-kronig" in health(w, S.real * 0.5 + 1j * S.imag, 1.0), "real part scaled by hand")
check("tail" in health(w, S, 2.0), "wrong weight")
```

**Line by line.**

- Keep this function. Run it on every self-energy you compute, download or are asked to referee.
:::

## This module on one page

- Ask who scatters, how strong, how dense, which dimension, which observable.
- Bubbles for long range, ladders for dilute, local for strong, vertices near order.
- Add mechanisms, count diagrams once.
- Benchmark on an exact small system before the big run.

| Common mistake | Better |
|---|---|
| Choosing the method your code has | Choose by physics, then find the code |
| More diagrams = better | Consistent sets, checked |

## Challenge questions

**1.** NiO: antiferromagnet, gap 4 eV, $U\approx8$ eV, ligand $p$ band 6 eV wide. Which method for (a) the gap, (b) photoemission above $T_N$, (c) magnon energies?

:::answer
(a) QSGW or hybrid functional in the antiferromagnetic state, or DFT + DMFT. (b) DFT + DMFT: the gap persists above $T_N=523$ K, so it isn't due to order. (c) Exchange constants from total energies or from the Green's function (Liechtenstein formula), then spin-wave theory. Check with a cluster model for the multiplets.
:::

**2.** A 2D semiconductor at low doping on a polar substrate. Which self-energies matter for the band edge?

:::answer
Screening by substrate and by carriers (GW with $\varepsilon(q,\omega)$ of the whole stack: gap shrinks by 0.1 to 0.5 eV); coupling to the material's own phonons (module 16) and to *remote* polar phonons of the substrate (Fröhlich type, module 17); at finite doping plasmons hybridise with these phonons. Charged impurities broaden the edge (SCBA with screened $u$).
:::

## Plan your project: the scoreboard

Hubbard ring with 4 sites, $\beta=4$. Calculate $\Sigma(k,\ii\omega_0)$ exactly and with Hartree–Fock, bare and self-consistent second order, GW (RPA with both spins), T-matrix, FLEX, Hubbard I and DMFT-like local second order, at half filling and at $n\approx0.35$, for $U=1,4,8$. Print the average relative error of the dynamic part.

**Plan before you code.** One function with Fourier transforms on a ring. For all approximations adjust $\mu_0$ of $G_0$ such that $n$ equals the exact density. $\Sigma(\tau)$ in space: second order $U^2G^2G(\beta-\tau)$, GW $W^c(\tau)G(\tau)$ with $W^c=U\frac{2U\chi_0}{1+2U\chi_0}$, T-matrix $\Sigma(\tau)=T(\tau)\,G(\beta-\tau)$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

L, beta, N, M = 4, 4.0, 256, 1024
k = 2 * np.pi * np.arange(L) / L; eps = -2 * np.cos(k)
wn = mb.matsubara(beta, N); iw = 1j * wn; nm = 2 * np.pi * np.arange(N) / beta
tau = np.linspace(0, beta, M + 1); h = beta / M
E = np.exp(-1j * np.outer(wn, tau)); C = np.exp(1j * np.outer(tau, nm)); P = np.exp(1j * np.outer(tau, wn))
x = 1j * wn * h; a0, b0 = (np.exp(x) - 1 - x) / x**2 * h, (np.exp(-x) - 1 + x) / x**2 * h
trap = np.full(M + 1, h); trap[[0, -1]] /= 2
F, B = (lambda y: np.fft.fft(y, axis=0)), (lambda y: np.fft.ifft(y, axis=0))
fwd = lambda s: (s[:, 1:-1] @ P[1:-1]) * (a0 + b0) + s[:, :1] * a0 + s[:, -1:] * P[-1] * b0       # tau -> i w

def green(mu0, S):                                                 # G(k, tau) for chemical potential mu0 and dynamic S
    xi = eps - mu0
    g = -np.exp(-xi[:, None] * tau) / (1 + np.exp(-beta * xi))[:, None]
    if S is None: return g
    return g + 2 / beta * ((1 / (iw - xi[:, None] - S) - 1 / (iw - xi[:, None])) @ E).real

def fill(n, S):
    lo, hi = -12.0, 12.0
    for _ in range(50):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if 1 + green(m, S)[:, 0].mean() < n / 2 else (lo, m)
    return green(lo, S)

def sigma(kind, U, n, G):
    g = B(G).real; gm = g[:, ::-1]                                  # g(r, tau), g(r, beta - tau)
    chi = g * gm                                                    # particle-hole bubble (positive)
    phi = g * g                                                     # particle-particle bubble
    if kind == "second": V = U**2 * chi; return fwd(F(V * g))
    if kind == "local":
        s = np.zeros_like(g); s[0] = U**2 * chi[0] * g[0]; return fwd(F(s))
    ph = (F(chi) * trap) @ C; pp = (F(phi) * trap) @ C
    w = np.full(N, 2.0); w[0] = 1
    back = lambda R: B((R * w) @ C.conj().T).real / beta
    if kind == "GW":                                                # 2 U^2 chi / (1 + 2 U chi)
        V = 2 * U**2 * chi + back(2 * U**2 * ph / (1 + 2 * U * ph) - 2 * U**2 * ph); return fwd(F(V * g))
    if kind == "FLEX":
        u = min(U, 0.95 / ph.real.max())
        V = U**2 * chi + back(u * u * (1.5 * ph / (1 - u * ph) + 0.5 * ph / (1 + u * ph) - 2 * ph)); return fwd(F(V * g))
    if kind == "T-matrix":                                          # U^2 phi / (1 + U phi)
        T = U**2 * phi + back(U**2 * pp / (1 + U * pp) - U**2 * pp); return fwd(F(T * gm))

def approx(kind, U, n, sc):
    G = fill(n, None); S = np.zeros((L, N), complex)
    for _ in range(40 if sc else 1):
        new = sigma(kind, U, n, G)
        S = 0.5 * S + 0.5 * new if sc else new
        if sc: G = fill(n, S)
    return S

hop = np.zeros((L, L))
for i in range(L): hop[i, (i + 1) % L] = hop[(i + 1) % L, i] = -1.0
def exact(U, mu):
    H, c = mb.hubbard(hop, U, mu)
    e, v = np.linalg.eigh(H); p = np.exp(-beta * (e - e[0])); p /= p.sum()
    n = 2 * np.sum(p * ((c[0] @ v) ** 2).sum(0))                    # both spins, per site
    z = np.array([iw[0], iw[1]]); S = []
    for q in k:
        A = v.T @ sum(np.exp(-1j * q * j) * c[j] for j in range(L)) @ v / np.sqrt(L)
        W = (p[:, None] + p[None]) * abs(A) ** 2
        G = np.array([np.sum(W / (y - (e[None] - e[:, None]))) for y in z])
        S.append(z + mu + 2 * np.cos(q) - 1 / G - U * n / 2)
    return n, np.array(S)

methods = [("second order, bare G", "second", False), ("second order, sc", "second", True), ("local second order", "local", False),
           ("GW (RPA), bare G", "GW", False), ("T-matrix, bare G", "T-matrix", False), ("T-matrix, sc", "T-matrix", True), ("FLEX, sc", "FLEX", True)]
for title, target in (("half filling", 1.0), ("dilute, n = 0.35", 0.35)):
    res = {}
    for U in (1.0, 4.0, 8.0):
        lo, hi = -3.0, U / 2 + 1e-9
        if target == 1.0: mu = U / 2
        else:
            for _ in range(25):
                mu = (lo + hi) / 2
                H, c = mb.hubbard(hop, U, mu); e, v = np.linalg.eigh(H); p = np.exp(-beta * (e - e[0])); p /= p.sum()
                if 2 * np.sum(p * ((c[0] @ v) ** 2).sum(0)) < target: lo = mu
                else: hi = mu
        n, S = exact(U, mu)
        err = lambda s: np.sum(abs(s[:, 0] - S[:, 0])) / np.sum(abs(S[:, 0]))
        res["Hartree-Fock", U] = 1.0
        for name, kind, sc in methods: res[name, U] = err(approx(kind, U, n, sc)[:, :2])
        m = n / 2; hub = U**2 * m * (1 - m) / (iw[:2] + mu - U * (1 - m))
        res["Hubbard I", U] = err(np.tile(hub, (L, 1)))
    print(f"\n{title}: average relative error of the dynamic self-energy at the lowest Matsubara frequency")
    print(f"  {'method':24s}  U = 1    U = 4    U = 8")
    for name in ["Hartree-Fock"] + [q[0] for q in methods] + ["Hubbard I"]:
        print(f"  {name:24s} " + "  ".join(f"{100*res[name, U]:5.0f} %" for U in (1.0, 4.0, 8.0)))
```

The program prints:

```text

half filling: average relative error of the dynamic self-energy at the lowest Matsubara frequency
  method                    U = 1    U = 4    U = 8
  Hartree-Fock               100 %    100 %    100 %
  second order, bare G         6 %     46 %     65 %
  second order, sc            21 %     79 %     93 %
  local second order          49 %     70 %     79 %
  GW (RPA), bare G            11 %     79 %     93 %
  T-matrix, bare G            37 %     82 %     93 %
  T-matrix, sc                44 %     89 %     97 %
  FLEX, sc                    44 %     34 %     68 %
  Hubbard I                  406 %    244 %    136 %

dilute, n = 0.35: average relative error of the dynamic self-energy at the lowest Matsubara frequency
  method                    U = 1    U = 4    U = 8
  Hartree-Fock               100 %    100 %    100 %
  second order, bare G        15 %     46 %     90 %
  second order, sc            13 %     25 %     31 %
  local second order          20 %     44 %     87 %
  GW (RPA), bare G            61 %     30 %     29 %
  T-matrix, bare G            11 %     20 %     21 %
  T-matrix, sc                12 %     24 %     27 %
  FLEX, sc                    28 %    106 %    155 %
  Hubbard I                  156 %     72 %     39 %
```

**Line by line.**

- `green` and `fwd` are the transforms used throughout the course. `fill` finds the chemical potential for the density, so that all methods are compared at the same $n$.
- All approximations are one line each in space and imaginary time: a product of $G$ with an effective interaction.
- In `exact` the Hartree part $\frac{Un}2$ is subtracted. Hartree–Fock has no dynamic part, so its error is 100 % by definition.
- **Half filling**: bare second order is best at weak coupling and better than its self-consistent version throughout. At $U=4$ FLEX takes the lead, since antiferromagnetic fluctuations dominate. At $U=8$ nobody is good: this needs a cluster method. Hubbard I overshoots most at small $U$ and improves with growing $U$, as an atomic theory should.
- **Dilute**: the T-matrix wins, and its lead over second order grows with $U$. GW at $U=1$ is 60 % off, the self-screening error of module 12. FLEX fails.
- No column has the same winner everywhere. That's the message of this course: *the physics selects the diagrams.*
:::

**Going further.** Add your own method to the list and see where it stands. Then change temperature.

## The research frontier

The field moves towards systematic combinations: positive-definite vertex corrections, embedding of high-level methods in GW, machine-learned solvers, and stochastic evaluation with controlled errors. New benchmarks come from quantum simulators.

**Read next.** The [Self-Energy Atlas](../atlas.html) has all scenarios on one page, and the [bookshelf](../bookshelf.html) tells where to go deeper.

## Ten books, one chapter

:::merge
all: Every book ends with the advice to know the physics before choosing diagrams.
mattuck 6:34.1; 10:34.1 | explains by pictures which diagrams dominate at high and low density.
martin 15:34.2; 21:34.3; 3:34.1 | compares approximations on models and combines them.
stefanucci 10:34.2; 17:34.5 | lists exact constraints and simplified methods.
bruus 13:34.1 | gives a clear strategy for selecting diagrams.
coleman 1:34.1; 17:34.1 | places scales and emergence before formalism.
mahan 5:34.2 | compares many theories for one system, the electron gas.
altland 6:34.1 | lets the renormalisation group choose.
differ: Taste. Some authors prefer exact models, some materials, some general structure. Read at least one of each kind.
:::

**Further reading on this topic**

:::books
leblanc | All of it | A model for honest comparison
martin | Chapter 21 | Combining methods
:::
