---
title: "Path Integrals and Auxiliary Fields"
part: Part VI · Fields, Bosons and Flows
focus: ★★ Important
time: 7 h
summary: Many-body theory as an integral over histories. Coherent states and Grassmann numbers; the action and Green's functions; integrating out a bath or a boson; the Hubbard–Stratonovich transformation; saddle points as mean fields and fluctuations as RPA; the self-energy of electrons in a random static field and the pseudogap; and the link to numerical methods. Project - the Hubbard dimer with auxiliary fields, static and dynamic.
tag: Replace electrons that push each other by free electrons in a fluctuating field, and average over the field.
first: 1,3,4,5
---

Diagrams expand. A path integral doesn't have to: it writes the partition function as a sum over all histories, exactly. Mean fields, RPA, instantons, Monte Carlo and Ginzburg–Landau theory are different ways to do the same integral.

:::start
plain: Two people pull at the two ends of a rope. You can describe each pull on the other. Or you can say: both feel the tension in the rope, and the tension trembles. The second description has no direct force between the people, only a trembling field that both feel.
can: write the action of a many-electron model
can: decouple an interaction with a field
can: recognise mean field and RPA as first steps of one expansion
words: path integral, Grassmann number, Hubbard–Stratonovich transformation, saddle point, Gaussian fluctuations, static path approximation
:::

## 29.1 The integral

Cut $\ee^{-\beta H}$ into $M$ small steps and insert coherent states. For bosons the fields are complex functions $\phi(\tau)$ with $\phi(\beta)=\phi(0)$, for fermions **Grassmann** fields that anticommute, $\psi(\beta)=-\psi(0)$:

$$Z=\int D[\bar\psi\psi]\,\ee^{-S},\qquad S=\int_0^\beta\dd\tau\left[\sum_\alpha\bar\psi_\alpha(\partial_\tau-\mu)\psi_\alpha+H(\bar\psi,\psi)\right].$$

Gaussian integrals give everything: $\int D[\bar\psi\psi]\,\ee^{-\bar\psi A\psi}=\det A$ (bosons: $1/\det A$), and $\langle\psi\bar\psi\rangle=A^{-1}$. So $G=-\langle\psi\bar\psi\rangle$ with $-G_0^{-1}=\partial_\tau+h-\mu$, and Wick's theorem is a property of Gaussian integrals.

:::exercise A determinant is a partition function
For one level discretise time in $M$ steps: the matrix $A$ has 1 on the diagonal, $-(1-\Delta\tau\,\xi)$ just below it, and $+(1-\Delta\tau\,\xi)$ in the upper right corner (antiperiodic). Write `z_fermion(xi, beta, M)` $=\det A$, and `z_boson` with the opposite corner sign and $1/\det$.

```python starter
import numpy as np

def z_fermion(xi, beta, M):
    a = 1 - beta / M * xi
    A = np.eye(M) - a * np.eye(M, k=-1)
    return np.linalg.det(A)

def z_boson(xi, beta, M):
    return 1.0
```

```python solution
import numpy as np

def matrix(xi, beta, M, corner):
    a = 1 - beta / M * xi
    A = np.eye(M) - a * np.eye(M, k=-1)
    A[0, -1] += corner * a
    return np.linalg.det(A)

def z_fermion(xi, beta, M):
    return matrix(xi, beta, M, +1)

def z_boson(xi, beta, M):
    return 1 / matrix(xi, beta, M, -1)
```

```python tests
import numpy as np
check_close(z_fermion(0.7, 2.0, 800), 1 + np.exp(-1.4), "1 + exp(-beta xi)", tol=2e-3)
check_close(z_boson(0.7, 2.0, 800), 1 / (1 - np.exp(-1.4)), "1 / (1 - exp(-beta xi))", tol=5e-3)
```

**Line by line.**

- Expanding the determinant gives two terms: the diagonal, and the product around the circle, $a^M\to\ee^{-\beta\xi}$. Its sign is the statistics.
- Without the corner (starter) the circle is open and only the empty state is counted.
:::

## 29.2 Integrating out

If a field appears only quadratically, it can be integrated out *exactly*:

- a bath of free electrons: $S_{\rm eff}=\bar\psi\left[-G_0^{-1}+\Delta(\tau-\tau')\right]\psi$, the hybridisation of module 7;
- phonons coupled to the density: a retarded interaction $-\frac12\int n(\tau)\,g^2|D(\tau-\tau')|\,n(\tau')$, attractive at low frequency (module 16);
- photons: the Coulomb force.

"Integrating out" is the field-theory name for eliminating degrees of freedom. The self-energy is what it leaves behind.

## 29.3 Hubbard–Stratonovich

The interaction is quartic. Make it quadratic with a new field (completing a square):

$$\ee^{\frac{a}{2}\hat m^2}=\sqrt{\frac a{2\pi}}\int\dd\varphi\;\ee^{-\frac a2\varphi^2+a\varphi\hat m}.$$

For the Hubbard model $Un_\up n_\dn=\frac U2n-\frac U2(n_\up-n_\dn)^2$, so the field couples to the *spin*: electrons in a magnetic field that changes in time and space. Then integrate out the electrons:

$$Z=\int D\varphi\;\ee^{-S[\varphi]},\qquad S[\varphi]=\frac U2\int\varphi^2-\operatorname{Tr}\ln\left[-G_0^{-1}-U\varphi\sigma_z\right].$$

| Step | Gives |
|---|---|
| saddle point $\frac{\delta S}{\delta\varphi}=0$ | mean field (module 9) |
| Gaussian fluctuations around it | RPA (module 11), collective modes |
| quartic terms | Ginzburg–Landau theory, interaction of modes |
| all static fields | static path approximation, thermal local moments |
| everything, by sampling | auxiliary-field Monte Carlo (module 33) |

The choice of the decoupling (spin, charge, pairing) doesn't matter for the exact integral, but very much for a mean-field approximation.

:::widget hs
:::

:::quiz single
Expand $\operatorname{Tr}\ln$ to second order in $\varphi$. What stands in front of $\varphi_q\varphi_{-q}$?
- [x] $\frac U2\left[1-U\chi_0(q)\right]$, the Stoner factor
- [ ] the density
- [ ] $U$ only
- [ ] the self-energy
> With $\chi_0=-\sum GG$ per spin (module 14). When it changes sign the saddle at $\varphi=0$ becomes unstable: mean-field transition. The inverse is the propagator of spin fluctuations.
:::

:::quiz single
Which field would you choose to describe a superconductor by a Hubbard–Stratonovich transformation?
- [ ] One coupled to the density
- [x] A complex field coupled to pairs $c_\dn c_\up$
- [ ] None
- [ ] One coupled to the spin
> Its saddle point is the gap function. The exact integral doesn't care, but the mean field does.
:::

## 29.4 The self-energy of a fluctuating field

$G=\langle G[\varphi]\rangle_\varphi$: an electron in a random field, averaged. For slow, long-ranged fluctuations near order with wave vector $\mathbf Q$ take the field as static, with random amplitude (Lee, Rice, Anderson; Sadovskii). For given amplitude $\Delta$, $G=\frac{1}{\omega-\xi-\frac{\Delta^2}{\omega+\xi}}$ (nesting). Average over a Gaussian distribution of a real or complex $\Delta$: the gap fills up and becomes a **pseudogap**.

:::exercise Pseudogap from averaging
Complex order parameter: $x=|\Delta|^2/\Delta_0^2$ is distributed as $\ee^{-x}$. Write `dos(w, D0)`: the average over $x$ of the normalised density of states $\frac{|\omega|}{\sqrt{\omega^2-\Delta^2}}\theta(|\omega|-\Delta)$.

```python starter
import numpy as np

def dos(w, D0):
    return float(abs(w) > D0) * abs(w) / np.sqrt(abs(w**2 - D0**2) + 1e-12)
```

```python solution
import numpy as np

def dos(w, D0):
    # x from 0 to X = (w/D0)^2; substitute sqrt(X - x) = s to remove the root
    X = (w / D0) ** 2
    s = (np.arange(4000) + 0.5) / 4000 * np.sqrt(X)
    return np.sqrt(X) * 2 * np.mean(np.exp(-(X - s**2))) * np.sqrt(X)
```

```python tests
check_close(dos(0.1, 1.0), 2 * 0.01, "small energy: 2 (w/D0)^2, no hard gap", tol=1e-3)
check_close(dos(20.0, 1.0), 1.0, "far away: free electrons", tol=0.01)
check(dos(1.4, 1.0) > 1.0, "weight piles up above the gap scale")
```

**Line by line.**

- With $x=X-s^2$: $\int_0^X\ee^{-x}\frac{\sqrt X}{\sqrt{X-x}}\dd x=2\sqrt X\int_0^{\sqrt X}\ee^{-(X-s^2)}\dd s$.
- A sharp gap for each configuration, but none in the average: amplitude fluctuations fill it.
:::

## 29.5 When to think in fields

Fields are the natural language for symmetry breaking, topology (Berry phases of $\varphi$ appear as terms $\ii S\,\Omega$ in the spin action), and scaling. Diagrams are better for numbers. The two are one theory: each diagram is a term of the expansion of the path integral, and $\Gamma[G]$, the Legendre transform of $\ln Z$, is the Luttinger–Ward functional.

:::quiz multi
Which statements about Hubbard–Stratonovich transformations are right?
- [x] For repulsion coupled to density the field is imaginary, which leads to a sign or phase problem in sampling
- [x] They are exact identities
- [x] Different decouplings give different mean-field theories
- [ ] They remove the many-body problem
> The difficulty has moved into the integral over the field: $2^{LM}$ configurations for a discrete field.
:::

## This module on one page

- $Z=\int\ee^{-S}$; Gaussian integrals ↔ Wick, $\det A$ for fermions.
- Integrating out a quadratic field gives $\Delta$, retarded forces, $\Sigma$.
- Hubbard–Stratonovich: free electrons in a fluctuating field.
- Saddle = mean field; Gaussian = RPA; static fields = thermal moments.
- Average over slow fields → pseudogap.

| Common mistake | Better |
|---|---|
| Hartree–Fock–RPA from one decoupling | One field gives one channel only |
| Periodic boundary for fermion fields | Antiperiodic |

## Challenge questions

**1.** Why does the constant in front, $\sqrt{a/2\pi}$, matter?

:::answer
For expectation values at fixed $U$ it cancels. If you differentiate $\ln Z$ with respect to $U$ or $T$ to get energies, it contributes. In numerical work a missing normalisation is a common source of a wrong double occupancy.
:::

**2.** At high temperature the static path approximation is nearly exact. Why?

:::answer
The field $\varphi(\tau)$ lives on a circle of length $\beta$. Its Fourier modes $\nu_m\ne0$ have weight $\frac U2[1-U\chi_0(\ii\nu_m)]$ with $\chi_0\sim1/\nu_m^2$ small for $T\gg t$: they are trivial Gaussians that cancel against the normalisation. Only $\nu=0$ sees electrons.
:::

## Plan your project: the dimer with auxiliary fields

Compute the double occupancy of the half-filled Hubbard dimer at $U=4$ for various $T$ from (a) exact diagonalisation, (b) unrestricted mean field, (c) static path approximation, (d) full sum over a discrete time-dependent field with 8 time slices (65 536 configurations).

**Plan before you code.** (c) $\ee^{\beta\frac U2\hat m^2}$ per site with a static $\varphi_i$. (d) Hirsch: $\ee^{-\Delta\tau U(n_\up-\frac12)(n_\dn-\frac12)}=\frac12\ee^{-\Delta\tau U/4}\sum_{s=\pm1}\ee^{\lambda s(n_\up-n_\dn)}$, $\cosh\lambda=\ee^{\Delta\tau U/2}$. Double occupancy from $-\frac{1}{2\beta}\frac{\partial\ln Z}{\partial U}$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import mb

h = np.array([[0, -1.0], [-1.0, 0]])

def lnz_exact(U, b):                                             # H = kinetic + U sum (n_up - 1/2)(n_dn - 1/2)
    H, _ = mb.hubbard(h, U, U / 2)
    e = np.linalg.eigvalsh(H) + U / 2
    return np.log(np.sum(np.exp(-b * (e - e[0])))) - b * e[0]

def lnz_static(U, b, saddle=False):
    # U (n_up-1/2)(n_dn-1/2) = U/4 - U m^2 / 2;  electrons in fields -U phi s (s = +1, -1)
    if saddle:                                                   # unrestricted Hartree-Fock with staggered moment m
        m = np.linspace(0, 1, 4001); E = np.sqrt(1 + (U * m / 2) ** 2)
        return np.max(-b * U * m * m / 2 + 2 * np.log(2 + 2 * np.cosh(b * E)))
    x = np.linspace(-1, 1, 241) * (1.2 + 6 / np.sqrt(b * U)); dx = x[1] - x[0]
    P1, P2 = np.meshgrid(x, x, indexing="ij")
    a, d = -U * (P1 + P2) / 2, U * (P1 - P2) / 2
    E = np.sqrt(1 + d * d)
    ln = -b * U / 2 * (P1**2 + P2**2) - b * U / 2
    for s in (1, -1):
        ln = ln + np.logaddexp(0, -b * (s * a + E)) + np.logaddexp(0, -b * (s * a - E))
    m = ln.max()
    return m + np.log(np.sum(np.exp(ln - m)) * dx * dx * b * U / 2 / np.pi)

M = 8
S = np.array([[1 - 2 * (c >> k & 1) for k in range(2 * M)] for c in range(4**M)], float).reshape(-1, M, 2)
def lnz_field(U, b):
    dt = b / M; lam = np.arccosh(np.exp(dt * U / 2))
    e, v = np.linalg.eigh(h)
    K = (v * np.exp(-dt * e / 2)) @ v.T                          # symmetric (second-order) splitting
    w = np.ones(len(S))
    for s in (1, -1):
        B = np.broadcast_to(np.eye(2), (len(S), 2, 2))
        for k in range(M):
            B = K @ (np.exp(s * lam * S[:, k])[:, :, None] * (K @ B))
        tr = B[:, 0, 0] + B[:, 1, 1]; det = B[:, 0, 0] * B[:, 1, 1] - B[:, 0, 1] * B[:, 1, 0]
        w = w * (1 + tr + det)                                    # det(1 + B)
    # exp(-dt U (n-1/2)(n-1/2)) = 1/2 exp(-dt U/4) sum exp(lam s (n_up - n_dn))
    return np.log(np.sum(w)) + 2 * M * np.log(0.5 * np.exp(-dt * U / 4)), w.min()

def docc(f, U, b, d=0.01):                                       # <(n-1/2)(n-1/2)> + 1/4 per site
    return 0.25 - (f(U + d, b) - f(U - d, b)) / (2 * d) / (2 * b)

U = 4.0
print("double occupancy per site at U = 4")
print("    T     exact     mean field   static path   8 time slices")
for T in (8.0, 4.0, 2.0, 1.0, 0.5):
    b = 1 / T
    r = [docc(lnz_exact, U, b), docc(lambda u, b: lnz_static(u, b, True), U, b), docc(lnz_static, U, b), docc(lambda u, b: lnz_field(u, b)[0], U, b)]
    print(f"  {T:4.1f}   {r[0]:.4f}     {r[1]:.4f}       {r[2]:.4f}        {r[3]:.4f}")
print("ground state, exact formula:", round(0.25 * (1 - U / np.sqrt(U * U + 16)), 4))
print("smallest weight among all 65536 fields:", f"{lnz_field(U, 1.0)[1]:.3f}", "(positive: no sign problem at half filling)")
```

The program prints:

```text
double occupancy per site at U = 4
    T     exact     mean field   static path   8 time slices
   8.0   0.2191     0.2500       0.2196        0.2191
   4.0   0.1900     0.2500       0.1918        0.1899
   2.0   0.1419     0.2500       0.1454        0.1418
   1.0   0.0877     0.2500       0.0849        0.0868
   0.5   0.0594     0.0833       0.0360        0.0539
ground state, exact formula: 0.0732
smallest weight among all 65536 fields: 25.869 (positive: no sign problem at half filling)
```

**Line by line.**

- The electrons are free for a given field, so their trace is $\det(1+B)$ with a product of $2\times2$ matrices. For two sites $\det(1+B)=1+\operatorname{tr}B+\det B$.
- *Mean field* takes the best single field. At high temperature its moment vanishes and it returns the uncorrelated value 0.25.
- The *static path* approximation averages over all constant fields. It is nearly exact at high temperature: local moments exist without order. It fails on cooling, when the moments begin to fluctuate in time.
- Eight *time slices* are close to exact until $\Delta\tau$ gets too large at the lowest temperature. The splitting error is of order $\Delta\tau^2$.
- For larger lattices the sum over $2^{LM}$ fields can't be done by enumeration. Sampling it by Monte Carlo is the determinantal quantum Monte Carlo method.
:::

**Going further.** Couple the field to the charge instead and see negative (or complex) weights.

## The research frontier

Fluctuating-field theories with thermal spin configurations on large lattices describe Mott physics at finite temperature at low cost. Theories of deconfined criticality and emergent gauge fields start from the same transformation.

**Read next.** Module 30: Bose systems.

## Sixteen books, one chapter

:::merge
all: Coherent states turn the trace into an integral over fields, and an auxiliary field makes interacting electrons free.
altland 1:29.1; 3:29.1; 4:29.3,29.4; 5:29.3; 8:29.5; 9:29.5; 10:29.5 | is written in this language throughout, up to gauge theory and topological terms.
coleman 12:29.1,29.2,29.3; 13:29.3; 11:29.3 | gives the most careful derivation for fermions, and uses it for magnetism.
bruus 11:29.2; 17:29.2 | gets retarded interactions with operators instead of fields.
mattuck 17:29.3,29.4 | discusses the field theory of phase transitions with diagrams.
agd 3:29.2 | shows the operator approach to the same objects.
fetter 7:29.1 | keeps operators; compare its generating function with a path integral.
martin 8:29.5; 25:29.1 | uses functionals, and world lines in Monte Carlo.
stefanucci 11:29.5 | has the functional formalism without fields.
negele 1:29.1; 7:29.3,29.4 | develops functional integrals and loop expansions in detail.
wen 2:29.1,29.2 | includes dissipation from integrating out a bath.
fradkin 1:29.5 | explains why condensed matter needs field theory.
differ: Sign of S and G; the measure. Only ratios of integrals are physical, except for thermodynamics.
:::

**Further reading on this topic**

:::books
altland | Chapters 3 to 5 | Field integral methods with solved problems
coleman | Chapters 12 and 13 | Fermions and magnetism
:::
