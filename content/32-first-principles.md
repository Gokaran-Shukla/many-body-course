---
title: "Self-Energies for Real Materials"
part: Part VII · Computing
focus: ★★★ Core
time: 9 h
summary: From formulas to production runs. The workflow of a GW calculation and its four convergence parameters; plasmon poles and full frequency; Bethe–Salpeter spectra; electron–phonon self-energies with Wannier functions; DFT + DMFT step by step and constrained RPA; analytic continuation by Padé and maximum entropy; error bars; codes; and a checklist for reading papers. Project - maximum entropy against Padé.
tag: What to converge, what to distrust, and how to get from the imaginary axis to a spectrum.
first: 1,2,4,5
---

You now know the formulas. Real materials add bands, basis sets, core electrons and millions of matrix elements. The physics stays the same. Most mistakes come from convergence and from the last step to the real axis.

:::start
plain: A recipe tells you what to cook. A kitchen needs more: how hot is the oven really, when is the dough ready, which steps can wait. This module is the kitchen knowledge of many-body calculations.
can: plan and converge a GW calculation
can: continue data to the real axis with a sense of the error
can: read a DFT + DMFT paper critically
words: plasmon-pole model, k-point sampling, constrained RPA, Wannier function, maximum entropy method, Padé approximant, starting point dependence
:::

## 32.1 A GW run

1. **DFT ground state** with well-converged density. Functional and geometry matter: lattice constants from experiment or a good functional.
2. **Empty states**: hundreds to thousands of bands.
3. **Screening** $\varepsilon^{-1}_{\mathbf{GG'}}(\mathbf q,\omega)$.
4. **Self-energy** matrix elements $\bra n\Sigma(\omega)-v_{xc}\ket n$.
5. **Quasiparticle equation**, then interpolation of the corrected bands with Wannier functions.

| Parameter | Error if too small | How it converges |
|---|---|---|
| number of empty bands $N_b$ | gap wrong by up to 1 eV (ZnO!) | $\propto1/N_b$; extrapolate |
| cutoff of $\varepsilon$ | same; **coupled** with $N_b$ | $\propto1/E_c^{3/2}$ |
| $\mathbf k$ grid | 0.1 to 0.5 eV; severe in 2D | needs special treatment at $q\to0$ |
| frequency grid / plasmon-pole model | 0.1 to 0.3 eV for $d$ states | full frequency is safe |

The first two must be increased *together*. Convergence in one at a small value of the other looks perfect and is false.

In **2D materials** the Coulomb force must be cut between periodic images, and $\varepsilon(q)\to1$ for $q\to0$ sharply, so dense $\mathbf q$ sampling is needed. Spin–orbit coupling is added for heavy elements. Typical accuracy: 0.1 to 0.2 eV against experiment, after phonon corrections (module 16) and for quasiparticle (not optical) gaps.

:::exercise Extrapolate to infinitely many bands
Gaps computed with $N_b$ bands follow $E(N_b)=E_\infty+\frac a{N_b}$. Write `extrapolate(N, E)` with a least-squares fit that returns $(E_\infty,\ \text{largest residual})$.

```python starter
import numpy as np

def extrapolate(N, E):
    return E[-1], 0.0
```

```python solution
import numpy as np

def extrapolate(N, E):
    N, E = np.asarray(N, float), np.asarray(E, float)
    A = np.c_[np.ones(len(N)), 1 / N]
    c = np.linalg.lstsq(A, E, rcond=None)[0]
    return c[0], np.max(abs(A @ c - E))
```

```python tests
import numpy as np
N = np.array([200, 400, 800, 1600])
E = 3.40 - 150 / N
r = extrapolate(N, E)
check_close(r[0], 3.40, "true limit", tol=1e-9)
check(abs(E[-1] - 3.40) > 0.09, "even 1600 bands are still 0.09 eV off")
check(extrapolate(N, E + np.array([0.02, -0.02, 0.02, -0.02]))[1] > 0.01, "residual warns of noise")
```

**Line by line.**

- "The gap changed by less than 0.05 eV when I doubled the bands" isn't convergence for a $1/N$ law: the remaining error equals the last change.
:::

:::quiz single
A GW gap changes by 0.02 eV when the number of bands goes from 400 to 800. For a $1/N$ law the remaining error is about
- [ ] 0.0002 eV
- [ ] 0.002 eV
- [x] 0.02 eV
- [ ] 0.2 eV
> For $a/N$ the last change equals the remaining error. The dielectric cutoff must be raised together with the bands.
:::

## 32.2 Optical spectra

After GW: static $W$, electron–hole kernel, diagonalise (module 15). Converge the number of bands near the gap and above all the $\mathbf k$ grid: excitons that extend over 10 nm need a fine mesh. Optical gap = quasiparticle gap − binding energy. In monolayer MoS₂: about 2.6 to 2.8 eV minus 0.5 to 0.7 eV gives the measured 1.9 to 2.1 eV.

## 32.3 Electron–phonon

Density-functional perturbation theory gives $g_{mn}(\mathbf k,\mathbf q)$ on a coarse grid. **Wannier interpolation** (EPW and similar codes) brings it to $10^5$ to $10^6$ points. For $\Im\Sigma$ converge the smearing *with* the grid: smearing → 0 only after grid → ∞. In polar materials add the long-range Fröhlich part analytically before interpolation. Check: the sum rule $\lambda$ from two grids, the acoustic sum rule, translation invariance (Fan + Debye–Waller).

## 32.4 DFT + DMFT

1. DFT bands, projection onto localised orbitals: a small window (few bands, extended orbitals, small $U$) or a large one (with ligand $p$ states, compact orbitals, larger $U$).
2. Interaction: $U$, $J$ from constrained RPA *for the same orbitals*. Copying $U$ from another paper with another window is a classic error.
3. Impurity solver, usually CT-HYB: $\Sigma(\ii\omega_n)$ with statistical noise.
4. Double counting, new $\mu$, new density, back to 1 (charge self-consistency).
5. Continue $\Sigma$ or $G$ to the real axis.

Questions to ask of any such paper: orbitals and window? $U,J$ and their source? density–density or full interaction? temperature? charge self-consistent? how was the spectrum continued?

:::quiz single
Two groups study the same oxide. One uses $U=2.3$ eV with a $t_{2g}$ window, the other $U=7$ eV with a $p$–$d$ window. Who is wrong?
- [ ] The first
- [ ] The second
- [x] Possibly neither: $U$ belongs to the chosen orbitals and the screening included
- [ ] Both
> More bands in the model means more compact orbitals and fewer screening channels removed beforehand, so a larger $U$.
:::

## 32.5 Analytic continuation

Invert $G(\tau)=-\int\frac{\ee^{-\tau\omega}}{1+\ee^{-\beta\omega}}A(\omega)\dd\omega$. The kernel's singular values fall *exponentially*: errors of $10^{-5}$ in $G$ can become errors of order 1 in $A$.

- **Padé**: a rational function through the points. Excellent with $10^{-10}$ accuracy (GW, IPT). Useless with noise.
- **Maximum entropy**: minimise $\frac12\chi^2-\alpha S[A]$ with $S=-\int A\ln\frac{A}{D}$, $D$ a default model. Positive and stable; low-energy features good, high-energy features too broad.
- **Newer**: Nevanlinna interpolation (causal by construction, for precise data), stochastic and sparse-modelling methods.

Better still: avoid it. Read $Z$, $\Im\Sigma(0)$ and $A(0)$ on the imaginary axis (module 4), use real-frequency methods, or compare theory and experiment on the imaginary axis.

:::exercise How ill is the problem?
Build the kernel matrix for $\beta=20$, 100 times and 200 energies in $[-5,5]$. Write `usable(noise)` that returns the number of singular values larger than `noise` times the largest one: the amount of information in the data.

```python starter
import numpy as np

def usable(noise, beta=20.0):
    return 100
```

```python solution
import numpy as np

def usable(noise, beta=20.0):
    tau = np.linspace(0, beta, 100)
    w = np.linspace(-5, 5, 200)
    K = np.exp(-tau[:, None] * w - np.logaddexp(0, -beta * w))
    s = np.linalg.svd(K, compute_uv=False)
    return int(np.sum(s > noise * s[0]))
```

```python tests
a, b = usable(1e-3), usable(1e-10)
check(a < 15, "data with 0.1 % noise: some thirteen numbers, not a hundred")
check(b < 35, "even ten digits give only some thirty")
check(a < b, "better data, more information")
```

**Line by line.**

- `logaddexp` evaluates $\ln(1+\ee^{-\beta\omega})$ without overflow.
- With a dozen numbers you can fix position, width and weight of about four features. Any finer detail in a continued spectrum comes from the method, not from the data.
:::

:::quiz multi
A continued spectrum shows a small bump at 4 eV. What can you do to test it?
- [x] Change the default model
- [x] Repeat with independent Monte Carlo data
- [x] Continue Σ or the cumulant instead of $G$
- [ ] Increase the number of output frequencies
> If the bump moves or disappears, it isn't information. More output points don't add any.
:::

:::quiz single
Which statement about maximum entropy is right?
- [ ] It finds the exact spectrum
- [x] It gives the least structured spectrum compatible with the data
- [ ] It needs no error bars
- [ ] It works best without noise
> Peaks at high energy are broadened. Error bars of the input are essential.
:::

## 32.6 Codes

GW and BSE: BerkeleyGW, Yambo, ABINIT, VASP, WEST, exciting, FHI-aims, Turbomole. Electron–phonon: EPW, Perturbo, ABINIT. DMFT: TRIQS, w2dynamics, ComDMFT, DCore, eDMFT. NEGF: TranSIESTA, QuantumATK, SMEAGOL, NanoDCAL. Kadanoff–Baym: NESSi, CHEERS. Impurity solvers and Hubbard models: ALPS, iQIST, triqs/cthyb.

## This module on one page

- GW: converge bands and cutoff *together*, extrapolate as $1/N_b$; dense $\mathbf q$ in 2D.
- Electron–phonon: Wannier interpolation, grid before smearing.
- DFT + DMFT: orbitals, $U$ and double counting belong together.
- Continuation: ill-posed. Padé for exact data, maximum entropy for noisy ones.
- Read low-energy numbers on the imaginary axis.

| Common mistake | Better |
|---|---|
| Comparing a GW gap with an optical gap | Add the exciton, and phonons |
| Trusting fine structure after continuation | Vary method and default |

## Challenge questions

**1.** Why does ZnO need thousands of bands while silicon needs 200?

:::answer
Zinc's $3d$ electrons are compact. The Coulomb hole around such an electron has short wavelengths, so high-energy plane-wave-like states with large $\mathbf G$ are needed. The gap depends on the position of $3d$ and $2p$ states, which are affected differently. Early calculations with false convergence were off by 1 eV.
:::

**2.** What's the meaning of a negative $\Re\Sigma$ derivative giving $Z=0.75$ in GW for silicon, a "weakly correlated" solid?

:::answer
25 % of the weight sits in plasmon satellites some 17 eV away. Z here comes from high-energy plasmons, not from low-energy collisions. It multiplies photoemission intensities but doesn't produce heavy masses, since $\Sigma$'s momentum dependence compensates.
:::

## Plan your project: maximum entropy

Take a known spectrum with three peaks (a correlated metal), make $G(\tau)$ at $\beta=20$ with relative noise $10^{-5}$ to $10^{-3}$, and continue it with maximum entropy and with Padé. Measure the integrated error and compare features.

**Plan before you code.** Parametrise $A=D\exp(Vu)$ with the singular vectors $V$ (Bryan). Newton iterations for given $\alpha$. Choose the $\alpha$ where $\chi^2$ comes within 20 % of the number of data points.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

rng = np.random.default_rng(2)
beta, M = 20.0, 200
tau = np.linspace(0, beta, M + 1)
w = np.linspace(-6, 6, 401); dw = w[1] - w[0]
gauss = lambda c, s: np.exp(-(w - c) ** 2 / 2 / s**2) / s / np.sqrt(2 * np.pi)
A0 = 0.25 * gauss(0, 0.25) + 0.4 * gauss(-1.8, 0.6) + 0.35 * gauss(2.2, 0.7)
A0 /= A0.sum() * dw
K = np.exp(-tau[:, None] * w - np.logaddexp(0, -beta * w)) * dw           # -G = K A
exact = K @ A0
D = np.full(len(w), 1 / (w[-1] - w[0]))                                    # flat default model

def maxent(g, sig):
    Ks, gs = K / sig[:, None], g / sig
    U, s, Vt = np.linalg.svd(Ks, full_matrices=False)
    k = np.sum(s > 1e-8 * s[0]); U, s, V = U[:, :k], s[:k], Vt[:k].T
    u = np.zeros(k); best = None
    for alpha in np.geomspace(1e6, 1e-2, 160):
        for _ in range(200):                                               # Newton steps in the small singular space
            A = D * np.exp(V @ u)
            f = -alpha * u - s * (U.T @ (Ks @ A - gs))
            J = alpha * np.eye(k) + (s[:, None] * (U.T @ Ks)) @ (A[:, None] * V)
            du = np.linalg.solve(J, f)
            step = min(1.0, 0.5 / (1e-12 + np.max(abs(V @ du)[A > 1e-6])))
            u = u + step * du
            if np.max(abs(V @ du)) < 1e-7: break
        A = D * np.exp(V @ u)
        chi2 = np.sum((Ks @ A - gs) ** 2)
        if chi2 < 1.2 * len(g):                                            # stop when chi^2 is close to the number of data
            return A, alpha, chi2
    return A, alpha, chi2

err = lambda A: np.sum(abs(A - A0)) * dw
def features(A):
    c = np.argmin(abs(w)); lo, hi = w < -0.9, w > 0.9
    return f"A(0) = {A[c]:.3f}, peaks at {w[lo][np.argmax(A[lo])]:+.2f} and {w[hi][np.argmax(A[hi])]:+.2f}"
print(f"true spectrum:                 {features(A0)}")
print("method        noise     integrated error    features")
for noise in (1e-5, 1e-4, 1e-3):
    sig = noise * np.maximum(exact, 1e-3)
    g = exact + sig * rng.normal(size=M + 1)
    A, alpha, chi2 = maxent(g, sig)
    print(f"max. entropy  {noise:.0e}      {err(A):.3f}            {features(A)}   (norm {A.sum()*dw:.4f})")
wn = mb.matsubara(beta, 30)
Giw = (A0 * dw / (1j * wn[:, None] - w)).sum(1)
for noise in (0, 1e-10, 1e-6, 1e-4):
    z = Giw * (1 + noise * (rng.normal(size=30) + 1j * rng.normal(size=30)))
    P = -mb.pade(1j * wn, z, w + 0.02j).imag / np.pi
    print(f"Padé          {noise:.0e}      {err(P):.3f}            {features(P)},  lowest value {P.min():+.3f}")
```

The program prints:

```text
true spectrum:                 A(0) = 0.403, peaks at -1.80 and +2.19
method        noise     integrated error    features
max. entropy  1e-05      0.026            A(0) = 0.395, peaks at -1.80 and +2.19   (norm 1.0000)
max. entropy  1e-04      0.062            A(0) = 0.389, peaks at -1.77 and +2.16   (norm 1.0003)
max. entropy  1e-03      0.118            A(0) = 0.369, peaks at -1.68 and +2.04   (norm 1.0032)
Padé          0e+00      0.032            A(0) = 0.381, peaks at -1.80 and +2.19,  lowest value +0.000
Padé          1e-10      0.032            A(0) = 0.381, peaks at -1.80 and +2.19,  lowest value +0.000
Padé          1e-06      0.052            A(0) = 0.381, peaks at -1.86 and +2.28,  lowest value -0.000
Padé          1e-04      0.113            A(0) = 0.383, peaks at -1.89 and +2.16,  lowest value -0.001
```

**Line by line.**

- `K` is the ill-conditioned kernel. The search happens in the space of the few singular vectors that data can determine.
- $A=D\,\ee^{Vu}$ is positive by construction. Without data $A=D$.
- Starting with large $\alpha$ (all entropy) and lowering it in steps keeps Newton's method stable. The loop stops when the fit is as good as the noise allows: a fit that is "too good" would fit noise. Demand $\chi^2$ a little too small, and for some noise samples the result is full of false peaks. Try it.
- Maximum entropy finds the central peak and both bands, even at the largest noise, though blurred. The height $A(0)$ suffers first.
- Padé with perfect data gets all features right. (It's evaluated 0.02 above the axis, which costs a little height.) From $10^{-6}$ noise on the peaks shift, and at $10^{-4}$ its error is twice that of maximum entropy, with slightly negative values.
- The answer to "which method?" is therefore: how good are your data?
:::

**Going further.** Use a default model with a Gaussian instead of a constant and see which features change.

## The research frontier

Automated workflows compute GW gaps for thousands of materials with error control. Machine learning predicts screened interactions, self-energy matrices and $U$ values. The next bottleneck is error estimates one can believe.

**Read next.** Module 33: numerically exact methods.

## Sixteen books, one chapter

:::merge
all: Turning Σ into numbers for solids is mostly a matter of screening, basis sets and continuation.
martin 12:32.1,32.2; 13:32.1; 19:32.4; 20:32.4; 21:32.4; 14:32.2 | is the only one of the sixteen books that covers practice for GW, BSE and DMFT.
mahan 5:32.1; 9:32.2 | gives the electron gas data on which functionals are based, and optics of solids.
stefanucci 15:32.1; 16:32.3; 17:32.5 | contains numerical results for the electron gas and the formal basis of electron–phonon theory from first principles.
fetter 15:32.1 | shows the same programme for atomic nuclei.
bruus 14:32.1 | provides the RPA dielectric function used in every GW code.
differ: Band gaps: direct, indirect, optical and quasiparticle values are often mixed up in comparisons.
:::

**Further reading on this topic**

:::books
golze | All of it | GW in practice
giustino | Computational sections | Wannier interpolation of couplings
kotliar | Sections on implementation | DFT + DMFT
:::
