---
title: "Superconductors: the Self-Energy as a Matrix"
part: Part III · Electrons and Bosons
focus: ★★ Important
time: 7 h
summary: Pairing in the language of self-energies. Nambu's doubling; anomalous propagators and the off-diagonal self-energy; elimination of the hole and the gap as a pole; the BCS gap equation; Eliashberg's equations on the Matsubara axis; Coulomb repulsion and μ*; impurities and Anderson's theorem; the proximity effect as an embedding self-energy; and Andreev bound states. Project - Eliashberg theory from λ to the gap and the tunnelling spectrum.
tag: Scenario 10. An electron can turn into a hole. Σ gets off-diagonal elements, and these are the gap.
first: 1,2,3,5
---

In a superconductor the number of pairs isn't sharp. An electron may disappear into the condensate and leave a hole. The self-energy must therefore connect electrons with holes. Everything else stays as before: diagrams, Dyson's equation, phonons, impurities, leads. (The [superconductivity course](https://gokaran-shukla.github.io/superconductivity-course/) treats the physics in full. Here we look at $\Sigma$.)

:::start
plain: Imagine a dance where any single dancer can slip into the crowd of couples and in exchange someone else steps out on the other side of the floor. If you follow one dancer, you see a person that is sometimes here, sometimes there. The rate of these exchanges is the gap.
can: write Green's functions in Nambu form
can: solve the Eliashberg equations
can: use a superconducting lead as a self-energy
words: Nambu spinor, anomalous Green's function, gap function, Eliashberg equations, Coulomb pseudopotential, Anderson's theorem, proximity effect, Andreev bound state
:::

## 18.1 Doubling

Combine an electron and a hole of opposite spin and momentum, $\Psi_{\mathbf k}=\begin{pmatrix}c_{\mathbf k\up}\\c^\dagger_{-\mathbf k\dn}\end{pmatrix}$. The Green's function is a $2\times2$ matrix with $G$ on the diagonal and the **anomalous** $F=-\langle Tc_{\mathbf k\up}c_{-\mathbf k\dn}\rangle$ off it. Dyson's equation is unchanged:

$$\hat G^{-1}=\ii\omega_n-\xi_{\mathbf k}\tau_3-\hat\Sigma,\qquad\hat\Sigma=(1-Z)\,\ii\omega_n+\phi\,\tau_1+\chi\tau_3 .$$

$$\hat G=\frac{\ii\omega_nZ+\xi\tau_3+\phi\tau_1}{(\ii\omega_nZ)^2-\xi^2-\phi^2},\qquad\Delta=\frac{\phi}{Z} .$$

| | |
|---|---|
| **Scenario** | attraction by phonons or other bosons below $T_c$ |
| **Diagram** | boson arc over a normal line (diagonal) and over an anomalous line (off-diagonal) |
| **Self-energy** | $\hat\Sigma(k)=-\frac1\beta\sum_{k'}\lvert g\rvert^2D(k-k')\,\tau_3\hat G(k')\tau_3$ |
| **Valid** | Migdal: $\omega_D\ll E_F$ |

:::feyn Normal and anomalous self-energy: in the second one an electron comes in at both ends
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
p 1 1 4 1 0.7
g 6.5 1 7.5 1
. 7.5 1
g 9 1 7.5 1
g 9 1 10.5 1
. 10.5 1
g 11.5 1 10.5 1
p 7.5 1 10.5 1 0.7
t 9 1.45 F
:::

## 18.2 The gap as a pole of Σ

Keep only the electron. Eliminating the hole as in module 2 gives

$$G(\mathbf k,\omega)=\frac{1}{\omega-\xi_{\mathbf k}-\dfrac{\Delta^2}{\omega+\xi_{\mathbf k}}} .$$

A "normal" self-energy $\frac{\Delta^2}{\omega+\xi_{\mathbf k}}$ with a pole on the Fermi surface at $\omega=0$. Compare: Mott insulator $\frac{U^2/4}{\omega}$, density wave $\frac{\Delta^2}{\omega-\xi_{\mathbf k+\mathbf Q}}$. The place of the pole in $\mathbf k$ tells the gaps apart. In the superconductor it lies at $-\xi_{\mathbf k}$, so the gap is always tied to the Fermi surface.

:::widget nambu
:::

:::exercise Matrix or elimination
Write `g11(w, xi, D)` once by inverting the $2\times2$ matrix and `g11_sigma(w, xi, D)` with the self-energy. Also return the two pole positions and weights from `poles(xi, D)`.

```python starter
import numpy as np

def g11(w, xi, D):
    return 1 / (w - xi)

def g11_sigma(w, xi, D):
    return 1 / (w - xi - D**2 / (w - xi))

def poles(xi, D):
    return [(xi, 1.0)]
```

```python solution
import numpy as np

def g11(w, xi, D):
    return np.linalg.inv(np.array([[w - xi, -D], [-D, w + xi]]))[0, 0]

def g11_sigma(w, xi, D):
    return 1 / (w - xi - D**2 / (w + xi))

def poles(xi, D):
    E = np.sqrt(xi**2 + D**2)
    return [(E, 0.5 * (1 + xi / E)), (-E, 0.5 * (1 - xi / E))]
```

```python tests
w = 0.3 + 0.2j
check_close(g11(w, 0.4, 0.5), g11_sigma(w, 0.4, 0.5), "both ways agree", tol=1e-10)
check_close(sum(z / (w - e) for e, z in poles(0.4, 0.5)), g11(w, 0.4, 0.5), "two poles with weights u^2 and v^2", tol=1e-10)
check_close(sum(z for e, z in poles(-1.0, 0.2)), 1.0, "total weight 1")
```

**Line by line.**

- $u^2=\frac12(1+\xi/E)$ is the electron part of the excitation at $+E$, $v^2$ that at $-E$.
- The hole energy enters with *opposite* sign: that's what distinguishes pairing from an ordinary hybridisation gap.
:::

:::quiz single
The self-energy $\Delta^2/(\omega+\xi_{\mathbf k})$ has a pole at $-\xi_{\mathbf k}$. What is at this energy?
- [ ] An impurity
- [ ] The Fermi level
- [x] The hole partner of the electron
- [ ] A phonon
> The electron can turn into a hole with energy $-\xi_{\mathbf k}$. At the Fermi surface both are degenerate, and the coupling Δ opens the gap.
:::

## 18.3 BCS and Eliashberg

An instantaneous attraction $-V$ up to $\omega_c$: $\Sigma$ is a constant $\Delta\tau_1$, and

$$1=V\rho_F\int_0^{\omega_c}\frac{\tanh(E/2T)}{E}\dd\xi,\qquad T_c=1.13\,\omega_c\ee^{-1/\rho V},\qquad2\Delta(0)=3.53\,k_BT_c .$$

With real phonons the attraction is *retarded*. On the Matsubara axis (constant density of states):

$$Z_n=1+\frac{\pi T}{\omega_n}\sum_m\lambda_{n-m}\frac{\omega_m}{\sqrt{\omega_m^2+\Delta_m^2}},\qquad Z_n\Delta_n=\pi T\sum_m\left(\lambda_{n-m}-\mu^*\right)\frac{\Delta_m}{\sqrt{\omega_m^2+\Delta_m^2}},$$

$$\lambda_{n}=\int\frac{2\Omega\,\alpha^2F(\Omega)}{\Omega^2+\nu_n^2}\dd\Omega .$$

The Coulomb repulsion acts at once, while phonons act late. Electrons avoid each other in time, and the repulsion is reduced to $\mu^*=\frac{\mu}{1+\mu\ln(E_F/\omega_D)}\approx0.1$. The formula of Allen and Dynes is a fit to these equations.

:::quiz single
What does the diagonal part $Z>1$ do to $T_c$?
- [ ] It raises it, because electrons are heavier
- [ ] It changes the sign of the gap
- [x] It lowers it: mass enhancement and weight loss weaken pairing, so $\frac{\lambda-\mu^*}{1+\lambda}$ replaces $\lambda-\mu^*$
- [ ] Nothing
> The same phonons that pair the electrons also dress and scatter them. BCS theory has only the first effect.
:::

## 18.4 Dirt

Average over non-magnetic impurities in Born approximation: $\hat\Sigma=n_iu^2\sum\tau_3\hat G\tau_3$. Both $\ii\omega_n$ and $\Delta$ are multiplied by the *same* factor $\eta_n=1+\frac{1}{2\tau\sqrt{\omega_n^2+\Delta^2}}$. So $\Delta$ and $T_c$ don't change: **Anderson's theorem**. *Magnetic* impurities scatter the partners differently, the factors differ, and $T_c$ falls (Abrikosov and Gor'kov): superconductivity ends at $\frac1{\tau_s}=0.88\,T_{c0}$, after a gapless region. For a $d$ wave, ordinary impurities break pairs too.

## 18.5 Superconducting leads

An embedding self-energy (module 7) works with a superconductor as lead. For a wide band

$$\hat\Sigma(\omega)=-\frac\Gamma2\,\frac{\omega-\Delta\,(\tau_1\cos\varphi+\tau_2\sin\varphi)}{\sqrt{\Delta^2-\omega^2}},\qquad|\omega|<\Delta .$$

Real inside the gap: no decay. The off-diagonal part induces a gap in the attached system: **proximity effect**. A level between two superconductors with phase difference $\varphi$ carries sharp **Andreev bound states**, and these carry the Josephson current.

:::exercise Andreev bound states
For a level at zero energy with two equal leads (total width $\Gamma$), poles obey $\omega\left(1+\frac{\Gamma}{\sqrt{\Delta^2-\omega^2}}\right)=\frac{\Gamma\Delta\cos(\varphi/2)}{\sqrt{\Delta^2-\omega^2}}$. Write `abs_energy(phi, Gamma, D)` for $0\le\varphi\le\pi$ by bisection. ($\Gamma$ here is the sum of both couplings divided by 2.)

```python starter
import numpy as np

def abs_energy(phi, Gamma, D=1.0):
    return D * np.cos(phi / 2)
```

```python solution
import numpy as np

def abs_energy(phi, Gamma, D=1.0):
    f = lambda w: w * (np.sqrt(D * D - w * w) + Gamma) - Gamma * D * np.cos(phi / 2)
    lo, hi = 0.0, D * np.cos(phi / 2)                   # f(lo) <= 0, f(hi) >= 0
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) < 0 else (lo, m)
    return lo
```

```python tests
import numpy as np
check_close(abs_energy(1.0, 1e5), np.cos(0.5), "strong coupling: perfect contact, D cos(phi/2)", tol=1e-4)
check_close(abs_energy(1.0, 1e-3), 1e-3 * np.cos(0.5), "weak coupling: small induced gap Gamma cos(phi/2)", tol=1e-5)
check_close(abs_energy(np.pi, 0.7), 0.0, "phi = pi: a zero-energy crossing", tol=1e-9)
```

**Line by line.**

- Multiplying by the square root avoids the singularity at $\omega=\Delta$.
- The dependence on $\varphi$ gives a current $I=\frac{2e}\hbar\frac{\partial E}{\partial\varphi}$ in equilibrium.
:::

:::quiz multi
Which self-energies open a gap at the Fermi level by a pole?
- [x] $\frac{\Delta^2}{\omega+\xi_{\mathbf k}}$
- [x] $\frac{U^2}{4\omega}$
- [ ] $-\lambda\omega$
- [x] $\frac{\Delta^2}{\omega-\xi_{\mathbf k+\mathbf Q}}$ at points with $\xi_{\mathbf k}=\xi_{\mathbf k+\mathbf Q}=0$
> The third belongs to a normal metal with heavier electrons.
:::

:::quiz single
A thin gold film on lead shows a small gap although gold isn't a superconductor. Its self-energy
- [ ] vanishes
- [ ] contains a new phonon
- [x] has an off-diagonal part from the neighbouring superconductor
- [ ] is purely real and diagonal
> Electrons that visit the lead come back as holes. The embedding self-energy carries the pairing over.
:::

## This module on one page

- Nambu: $\hat G^{-1}=\ii\omega_n-\xi\tau_3-\hat\Sigma$. The off-diagonal part is the pairing field.
- Seen from the electron: $\Sigma=\Delta^2/(\omega+\xi)$.
- Eliashberg: $Z$ and $\Delta$ from $\lambda_{n-m}-\mu^*$.
- Anderson's theorem; magnetic scattering breaks pairs.
- Superconducting lead: proximity and Andreev states.

| Common mistake | Better |
|---|---|
| Signs of $\phi$ and $\tau_3$ vertices | $\tau_3$ at each phonon vertex |
| Reading $\Delta_n$ as the gap edge | Solve $\Delta(\omega)=\omega$ on the real axis |

## Challenge questions

**1.** Show that ordinary impurities cancel in the gap equation.

:::answer
With $\tilde\omega_n=\eta_n\omega_n$, $\tilde\Delta_n=\eta_n\Delta$: $\frac{\tilde\Delta_n}{\sqrt{\tilde\omega_n^2+\tilde\Delta_n^2}}=\frac{\Delta}{\sqrt{\omega_n^2+\Delta^2}}$. The gap equation contains only this ratio (after integration over $\xi$). So neither $T_c$ nor $\Delta$ depends on $\tau$.
:::

**2.** Why isn't a magnetic field simply another $\hat\Sigma$?

:::answer
A Zeeman field is: it shifts $\omega\to\omega\mp h$. An orbital field changes the phase of the pair wave function from place to place. $\hat G$ then depends on two positions, and one solves for $\hat G(\mathbf r,\mathbf r')$ with $\Delta(\mathbf r)$: Gor'kov, Eilenberger, Usadel, or Ginzburg–Landau equations.
:::

## Plan your project: from λ to a tunnelling spectrum

Einstein phonon at $\Omega=10$ meV, $\lambda=1$, $\mu^*=0.1$. (a) Find $T_c$ and compare with Allen–Dynes for $\lambda=0.5,1,2$. (b) Solve for $\Delta_n,Z_n$ at $T=0.2T_c$, continue $\Delta(\omega)$ with Padé, and print the gap, $2\Delta/k_BT_c$ and the density of states around the phonon energy.

**Plan before you code.** $T_c$: the linearised equation has eigenvalue 1. $N(\omega)/N_0=\Re\frac{\omega}{\sqrt{\omega^2-\Delta(\omega)^2}}$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

Om, mus, kB = 10.0, 0.1, 0.08617                             # meV, -, meV/K
wc = 10 * Om                                                 # cutoff for mu*

def setup(T, lam):
    N = int(wc / (2 * np.pi * T)) + 1
    w = (2 * np.arange(-N, N) + 1) * np.pi * T
    L = lam * Om**2 / (Om**2 + (w[:, None] - w) ** 2)
    return w, L

def largest(T, lam):                                         # eigenvalue of the linear gap equation
    w, L = setup(T, lam)
    Z = 1 + np.pi * T / w * (L @ np.sign(w))
    d = np.sqrt(abs(w))                                      # symmetric form
    S = np.pi * T * (L - mus) / (d[:, None] * d)
    r = 1 / np.sqrt(Z)
    return np.linalg.eigvalsh(r[:, None] * S * r)[-1]

def tc(lam):
    lo, hi = 0.02, 5.0
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if largest(m, lam) > 1 else (lo, m)
    return lo

print("lambda   Tc Eliashberg (K)   Tc Allen-Dynes (K)   2 Delta / kTc")
for lam in (0.5, 1.0, 2.0):
    Tc = tc(lam)
    L1 = 2.46 * (1 + 3.8 * mus)
    f1 = (1 + (lam / L1) ** 1.5) ** (1 / 3)
    m = mus / (1 + mus * np.log(wc / Om))                    # mu* belongs to its cutoff: rescale from wc to Omega
    AD = f1 * Om / 1.2 * np.exp(-1.04 * (1 + lam) / (lam - m * (1 + 0.62 * lam)))
    T = 0.2 * Tc
    w, L = setup(T, lam)
    D = np.full(len(w), 1.7 * Tc)
    for _ in range(3000):
        R = np.sqrt(w * w + D * D)
        Z = 1 + np.pi * T / w * (L @ (w / R))
        new = np.pi * T * ((L - mus) @ (D / R)) / Z
        if abs(new - D).max() < 1e-10: break
        D = new
    pos = w > 0
    k = min(40, pos.sum())
    x = np.linspace(0, 30, 3001)
    Dw = mb.pade(1j * w[pos][:k], D[pos][:k].astype(complex), x + 0.02j)
    edge = x[np.where(x >= Dw.real)[0][0]]
    print(f"{lam:5.1f}      {Tc/kB:8.2f}            {AD/kB:8.2f}            {2*edge/Tc:6.3f}")
    if lam == 1.0:
        save = (x, Dw, edge, Z[len(w) // 2])
x, Dw, edge, Z0 = save
print(f"\nlambda = 1: gap edge {edge:.2f} meV, Z at the lowest frequency {Z0:.3f} (1 + lambda = 2)")
print("  (w - gap)/Omega    N(w)/N0    BCS value")
for r in (0.2, 0.5, 0.8, 1.0, 1.2, 1.6):
    v = edge + r * Om; i = np.argmin(abs(x - v))
    z = x[i] + 0.02j
    print(f"     {r:4.1f}             {(z/np.sqrt(z*z-Dw[i]**2)).real:7.4f}    {(z/np.sqrt(z*z-edge**2)).real:7.4f}")
```

The program prints:

```text
lambda   Tc Eliashberg (K)   Tc Allen-Dynes (K)   2 Delta / kTc
  0.5          1.85                1.87             3.636
  1.0          9.38                9.26             4.007
  2.0         20.25               19.68             5.066

lambda = 1: gap edge 1.62 meV, Z at the lowest frequency 1.955 (1 + lambda = 2)
  (w - gap)/Omega    N(w)/N0    BCS value
      0.2              1.1328     1.1182
      0.5              1.0503     1.0314
      0.8              1.0513     1.0145
      1.0              1.2499     1.0099
      1.2              0.9697     1.0071
      1.6              0.9888     1.0043
```

**Line by line.**

- `largest` symmetrises the linear gap equation, so the eigenvalue is real and grows as $T$ falls. $T_c$ is where it reaches 1.
- Allen–Dynes with the factor $f_1$ agrees within a few per cent. It was fitted to such solutions. Note the rescaling of $\mu^*$: its value has a meaning only together with the cutoff it was defined for. Forgetting this changes $T_c$ by up to 20 %.
- The ratio $2\Delta/k_BT_c$ is 3.53 in BCS theory and grows with $\lambda$: strong coupling, as in lead (4.4).
- $Z\approx1+\lambda$ at low frequency: the mass enhancement of module 16 is part of the superconducting state too. (The gap reduces it a little.)
- The density of states deviates from BCS near the energy $\Delta+\Omega$, first above, then below, by up to a quarter for this single sharp phonon and by a few per cent for real phonon spectra. McMillan and Rowell measured such wiggles in lead and *inverted* them to obtain $\alpha^2F$: a self-energy read from an experiment.
:::

**Going further.** Use a second positive Lorentzian in $\alpha^2F$ and try to recover it from $N(\omega)$.

## The research frontier

Full-bandwidth and momentum-dependent Eliashberg codes treat hydrides under pressure and two-dimensional superconductors. Including the dynamic Coulomb interaction from first principles instead of a fitted $\mu^*$ is becoming standard.

**Read next.** Part IV: strong correlation. Module 19 asks why metals look simple.

## Sixteen books, one chapter

:::merge
all: Pairing adds anomalous propagators, and Dyson's equation becomes a 2 × 2 matrix whose off-diagonal self-energy is the gap.
agd 7:18.1,18.3,18.4 | contains Gor'kov's equations and the theory of impurities by their inventors.
mattuck 15:18.1,18.2 | gives the simplest derivation with Nambu's diagrams.
fetter 13:18.1,18.3 | derives electrodynamics as well.
mahan 10:18.1,18.3,18.5 | includes tunnelling and the strong-coupling equations.
bruus 18:18.1,18.3 | is short and modern.
coleman 14:18.1,18.2,18.3; 15:18.3 | uses path integrals and goes on to retardation and anisotropic pairing.
altland 5:18.1,18.3 | derives the action of the superconductor from a Hubbard–Stratonovich field.
differ: τ-matrix conventions and the sign of F. Results for G and Δ² agree.
:::

**Further reading on this topic**

:::books
agd | Chapter 7 | The original field-theory treatment
coleman | Chapters 14 and 15 | Modern and physical
:::
