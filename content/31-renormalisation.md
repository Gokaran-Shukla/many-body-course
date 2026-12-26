---
title: "Renormalisation Group and Functional RG"
part: Part VI · Fields, Bosons and Flows
focus: ★★ Important
time: 7 h
summary: Self-energies from flow equations. Integrating out fast modes; relevant, irrelevant and marginal couplings; the Fermi surface and why only Cooper and forward scattering survive; competing logs in one dimension; critical points; the functional renormalisation group and its flow equation for Σ; truncations; and a worked quantum dot. Project - functional RG for the Anderson impurity.
tag: Scenario 19. Several channels compete, or many energy scales matter. Let the theory tell which one wins.
first: 1,2,3,5
---

Sometimes perturbation theory fails because of logarithms from many energy scales. The cure is to treat one scale at a time: integrate out the highest energies, adjust the couplings, repeat. Module 20 did it for the Kondo model. The functional version does it for whole self-energies and vertices.

:::start
plain: Look at a beach from the air and come lower. From high up you see a smooth line. Lower, bays. Lower still, stones. The rules that describe each view follow from the finer ones by leaving out details, and only a few properties survive the climb.
can: classify couplings
can: derive which interactions matter for a metal
can: integrate a flow equation for a self-energy
words: renormalisation group, fixed point, relevant coupling, marginal coupling, functional renormalisation group, flow equation, g-ology
:::

## 31.1 Three steps

1. **Integrate out** modes with energies between $\Lambda/s$ and $\Lambda$.
2. **Rescale** so that the cutoff looks the same.
3. Read the new couplings: a **flow** $\frac{\dd g}{\dd l}=\beta(g)$, $l=\ln s$.

At a **fixed point** nothing changes. A coupling is *relevant* if it grows towards low energy, *irrelevant* if it shrinks, *marginal* if it moves only logarithmically. Universality follows: systems with different details flow to the same fixed point. For $\phi^4$ theory of a magnet in $d=4-\varepsilon$ dimensions one gets critical exponents such as $\nu=\frac12+\frac{\varepsilon}{12}$.

:::widget rg
:::

## 31.2 The Fermi surface is special

For fermions one scales towards a *surface*. Shankar and Polchinski: at tree level, interactions between electrons near a generic Fermi surface are irrelevant except where kinematics allows all four on the surface:

- **forward scattering** $F(\theta)$: marginal and stays so. These are Landau's parameters.
- **Cooper channel** $V(\mathbf k,-\mathbf k\to\mathbf k',-\mathbf k')$: marginal, flows with one loop

$$\frac{\dd V_l}{\dd l}=-\rho_FV_l^2 .$$

Repulsion fades logarithmically ($\mu\to\mu^*$, module 18), attraction in *any* angular momentum channel grows: superconductivity at $T_c\sim\Lambda\,\ee^{-1/\rho|V_l|}$. So a Fermi liquid is a fixed point with one inbuilt instability (Kohn and Luttinger: even pure repulsion has some attractive $V_l$ at large $l$).

:::exercise μ* and Tc from a flow
Two-step flow: repulsion $\mu$ from $E_F$ down to $\omega_D$; there the phonon attraction $-\lambda$ joins; go on until the coupling diverges. Write `tc(mu, lam, EF, wD)` (0 if no divergence) using exact solutions of $\frac{\dd g}{\dd l}=-g^2$.

```python starter
import numpy as np

def tc(mu, lam, EF, wD):
    g = mu - lam
    return wD * np.exp(1 / g) if g < 0 else 0.0
```

```python solution
import numpy as np

def tc(mu, lam, EF, wD):
    mustar = mu / (1 + mu * np.log(EF / wD))
    g = mustar - lam
    return wD * np.exp(1 / g) if g < 0 else 0.0
```

```python tests
import numpy as np
check_close(tc(0.0, 0.3, 5.0, 0.03), 0.03 * np.exp(-1 / 0.3), "no repulsion: BCS")
check(tc(0.4, 0.3, 5.0, 0.03) > 0, "superconductivity although mu > lambda")
check_close(tc(0.4, 0.3, 5.0, 0.03), 0.03 * np.exp(-1 / (0.3 - 0.4 / (1 + 0.4 * np.log(5 / 0.03)))), "with mu* = 0.13")
```

**Line by line.**

- $g(l)=\frac{g_0}{1+g_0l}$ solves the flow. For negative $g$ it diverges at $l=\frac1{|g|}$.
- Between $E_F$ and $\omega_D$ only the instantaneous repulsion exists. That interval is what helps superconductivity.
:::

:::quiz single
Repulsive electrons with coupling $\mu=0.5$, and $E_F/\omega_D=150$. What is $\mu^*$?
- [ ] 0.5
- [x] 0.14
- [ ] 0.01
- [ ] 3
> $0.5/(1+0.5\cdot5.01)=0.143$. A large ratio of energies makes even strong repulsion harmless.
:::

## 31.3 Competing channels

In one dimension Cooper and Peierls logs have equal size (module 24). For spin-½ electrons with backscattering $g_1$, forward scattering $g_2$ (away from half filling, in suitable units)

$$\frac{\dd g_1}{\dd l}=-g_1^2,\qquad\frac{\dd(g_1-2g_2)}{\dd l}=0 .$$

$g_1>0$ flows to zero: Luttinger liquid. $g_1<0$ grows: spin gap. In two dimensions near van Hove points or nested pockets a handful of couplings compete, and the flow finds $d$-wave, $s_\pm$-wave or density-wave winners. This is **parquet** physics in differential form.

:::exercise g-ology
Integrate the flow for given $g_1,g_2$ to $l$: write `flow(g1, g2, l)` with the exact solution.

```python starter
def flow(g1, g2, l):
    return g1, g2
```

```python solution
def flow(g1, g2, l):
    a = g1 / (1 + g1 * l)
    return a, g2 - (g1 - a) / 2
```

```python tests
a, b = flow(0.4, 0.4, 1e6)
check_close((a, b), (0.0, 0.2), "repulsive Hubbard: fixed line at g2* = g2 - g1/2", tol=1e-5)
a, b = flow(0.4, 0.4, 3.0)
check_close(a - 2 * b, 0.4 - 0.8, "the invariant", tol=1e-12)
check(flow(-0.2, -0.2, 4.9)[0] < -5, "attraction: runs to strong coupling at l = 5")
```

**Line by line.**

- For the Hubbard model $g_1=g_2=U$ at the start. The end value of $g_2$ sets the Luttinger parameter $K_\rho$.
:::

## 31.4 A flow equation for Σ

The **functional renormalisation group** puts a cutoff $\Lambda$ into $G_0$, for example removes all frequencies $|\omega|<\Lambda$, and follows the exact change of all vertex functions with $\Lambda$ (Wetterich; Salmhofer, Honerkamp; Metzner). First equations:

$$\frac{\dd}{\dd\Lambda}\Sigma^\Lambda(1',1)=-\sum_{2,2'}S^\Lambda(2,2')\,\Gamma^\Lambda(1',2';1,2),\qquad S^\Lambda=G^\Lambda\frac{\dd[G_0^\Lambda]^{-1}}{\dd\Lambda}G^\Lambda,$$

and $\frac{\dd\Gamma}{\dd\Lambda}$ contains all three bubbles (pp, two ph) with one $G$ and one $S$. The hierarchy is cut after $\Gamma$. Start: $\Lambda=\infty$, $\Sigma=0$, $\Gamma=$ bare interaction. End: $\Lambda=0$.

:::feyn Flow of the self-energy: one line, the single-scale propagator S, closed on the running vertex
g 0 2 1.2 2
o 1.7 2 0.5 Γ
g 2.2 2 3.4 2
G 1.35 1.6 2.05 1.6 1.1
t 1.7 0.3 S
:::

| | |
|---|---|
| **Scenario** | competing instabilities, impurities in wires, dots with many levels |
| **Self-energy** | flows with the vertex; static in the simplest version |
| **Valid** | weak to intermediate coupling |
| **Cost** | solving ordinary differential equations |

:::quiz single
Replacing the running vertex by the bare interaction in the flow of Σ gives
- [ ] the exact answer
- [x] something close to Hartree–Fock, without the feedback of screening
- [ ] GW
- [ ] zero
> With the bare vertex the equation integrates to a (non-self-consistent, with $G^\Lambda$ partly self-consistent) Hartree–Fock result. The flowing $\Gamma$ brings screening and pairing in at each scale.
:::

:::quiz single
In functional RG, what does the flow start from at very large cutoff?
- [ ] Random numbers
- [ ] The mean-field solution
- [ ] The exact solution
- [x] The bare interaction and no self-energy
> No fluctuation has been integrated yet. Each step adds those at the current scale.
:::

## 31.5 What it can do

fRG treats all channels without bias, is cheap, finds leading instabilities from first-principles bands, and reproduces power laws of impurities in Luttinger liquids that defeat ordinary perturbation theory. Limits: truncation at the two-particle vertex isn't controlled at strong coupling. Multiloop fRG restores the full parquet solution, and starting the flow from the *DMFT* solution (DMF²RG) enters the strong coupling regime.

:::quiz multi
Which are marginal couplings of a weakly interacting electron system in two dimensions with a circular Fermi surface (tree level)?
- [ ] Umklapp at generic filling
- [x] Cooper scattering
- [ ] Six-fermion interactions
- [x] Forward scattering
> Three-body terms are irrelevant. Umklapp needs a Fermi surface that reaches special points.
:::

## This module on one page

- Integrate out, rescale, read the flow. Relevant, irrelevant, marginal.
- Fermi surface: forward scattering is marginal, Cooper channel flows: $\dot V=-\rho V^2$.
- $\mu^*$ is a flow result.
- fRG: $\dot\Sigma=-S\cdot\Gamma$, $\dot\Gamma=$ bubbles of all channels.

| Common mistake | Better |
|---|---|
| "The coupling diverges at $T_c$, so the theory is exact there" | The divergence marks the end of validity and the scale of order |
| Summing one channel when several have logs | Flow with all of them |

## Challenge questions

**1.** Show that a four-fermion interaction with generic momenta is irrelevant.

:::answer
Scale energies by $1/s$. Of the four momenta three are free; conservation fixes the fourth. For generic angles the fourth lies off the Fermi surface unless the angles are tuned. The phase space where all four are within $\Lambda$ shrinks as $\Lambda/E_F$ relative to forward and Cooper configurations. So its effective strength falls like $s^{-1}$.
:::

**2.** Why is $\ln(E_F/\omega_D)$ so useful to superconductors?

:::answer
Electrons follow at once, ions late. In the energy window between $\omega_D$ and $E_F$ repulsion alone flows, and it flows to weaker values. If the phonon energy approached $E_F$ (flat bands, hydrogen at extreme pressure) the reduction would be lost.
:::

## Plan your project: a quantum dot by functional RG

Single-level Anderson model with half width $\Gamma$, gate voltage $V_g$ (measured from the symmetric point). The simplest fRG with a sharp frequency cutoff gives two equations (Karrasch, Enss and Meden, 2006):
$$\frac{\dd V}{\dd\Lambda}=\frac{U_\Lambda V}{\pi[(\Gamma+\Lambda)^2+V^2]},\qquad\frac{\dd U_\Lambda}{\dd\Lambda}=\frac{2U_\Lambda^2V^2}{\pi[(\Gamma+\Lambda)^2+V^2]^2}.$$
Compute the occupation and the conductance $\frac{2e^2}{h}\sin^2(\pi n)$ as a function of $V_g$ for several $U$, find the Kondo plateau, and compare the charge response at $V_g=0$ with the exact series $\pi\Gamma\,\chi_c=1-u+0.5326u^2-0.1956u^3$, $u=\frac{U}{\pi\Gamma}$, and with restricted Hartree–Fock.

**Plan before you code.** Start at $\Lambda=10^4$ with $V=V_g$. Use the variable $\ln(\Lambda+\Gamma)$. $n=\frac12-\frac1\pi\arctan\frac{V(\Lambda=0)}{\Gamma}$ per spin.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

G = 1.0
def frg(Vg, U, steps=4000, flow_vertex=True):
    x = np.linspace(np.log(1e4), np.log(G), steps + 1); h = x[1] - x[0]     # x = ln(Lambda + Gamma)
    def rhs(y, V, u):
        s = np.exp(y); d = s * s + V * V                                      # dLambda = s dy
        return s * u * V / (np.pi * d), (s * 2 * u * u * V * V / (np.pi * d * d) if flow_vertex else 0.0)
    V, u = Vg, U
    for y in x[:-1]:
        a = rhs(y, V, u); b = rhs(y + h / 2, V + h / 2 * a[0], u + h / 2 * a[1])
        V, u = V + h * b[0], u + h * b[1]
    return V, u

occ = lambda V: 0.5 - np.arctan(V / G) / np.pi
def hartree(Vg, U):                                                            # restricted: V = Vg + U (n - 1/2)
    lo, hi = -abs(Vg) - U, abs(Vg) + U
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if m - Vg - U * (occ(m) - 0.5) < 0 else (lo, m)
    return lo

print("charge response at the symmetric point, pi Gamma chi_c")
print("  u = U/(pi Gamma)     fRG     exact series   Hartree-Fock")
for u in (0.1, 0.3, 0.6, 1.0):
    U = u * np.pi * G
    f = frg(1e-3, U)[0] / 1e-3
    print(f"        {u:3.1f}          {f:7.4f}     {1-u+0.5326*u*u-0.1956*u**3:7.4f}        {1/(1+u):7.4f}")

U = 8 * np.pi * G / 2                                                           # u = 4
print(f"\ngate sweep, U = {U:.2f} Gamma:  conductance in 2e^2/h")
print("  Vg/U    n per spin (fRG)   G (fRG)    G (Hartree-Fock)    U at the end / U")
for r in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8):
    V, ue = frg(r * U, U); v = hartree(r * U, U)
    c = lambda q: np.sin(np.pi * occ(q)) ** 2
    print(f"  {r:4.2f}       {occ(V):7.4f}         {c(V):7.4f}      {c(v):7.4f}               {ue/U:6.3f}")
half = [next(q for q in np.linspace(0, 1.5, 301) if np.sin(np.pi * occ(frg(q * u * np.pi, u * np.pi, 800)[0])) ** 2 < 0.5) for u in (2, 4, 8)]
print("half width of the conductance plateau in units of U, for u = 2, 4, 8:", [round(float(q), 3) for q in half])
```

The program prints:

```text
charge response at the symmetric point, pi Gamma chi_c
  u = U/(pi Gamma)     fRG     exact series   Hartree-Fock
        0.1           0.9048      0.9051         0.9091
        0.3           0.7408      0.7427         0.7692
        0.6           0.5488      0.5495         0.6250
        1.0           0.3679      0.3370         0.5000

gate sweep, U = 12.57 Gamma:  conductance in 2e^2/h
  Vg/U    n per spin (fRG)   G (fRG)    G (Hartree-Fock)    U at the end / U
  0.00        0.5000          1.0000       1.0000                1.000
  0.10        0.4915          0.9993       0.9387                0.951
  0.20        0.4739          0.9933       0.7754                0.807
  0.30        0.4255          0.9462       0.5630                0.590
  0.40        0.3154          0.6997       0.3623                0.407
  0.50        0.1958          0.3331       0.2133                0.367
  0.60        0.1263          0.1493       0.1219                0.402
  0.80        0.0683          0.0453       0.0447                0.499
half width of the conductance plateau in units of U, for u = 2, 4, 8: [0.495, 0.455, 0.44]
```

**Line by line.**

- `rhs` contains the whole theory: the level $V$ is pulled to zero by the interaction on every scale, and the interaction itself flows if the level is off resonance.
- With $V\ll\Gamma$ the first equation integrates to $V(0)=V_g\,\ee^{-U/\pi\Gamma}$. Expanded, $1-u+\frac{u^2}2$: correct in first order, close to exact in second.
- The gate sweep shows the **Kondo plateau**: conductance stays near $\frac{2e^2}{h}$ while the gate moves by a large part of $U$. Hartree–Fock without symmetry breaking makes this much narrower.
- The plateau's half width approaches $\frac U2$ for large $u$, as it should: that's the region with one electron on the dot. A flow with two numbers gets this right.
- What such a static version can't give is the width of the Kondo peak: that needs a frequency-dependent $\Sigma$.
:::

**Going further.** Add a magnetic field: two level equations, one for each spin, coupled by $U$.

## The research frontier

Multiloop and tensor-compressed fRG with full frequency dependence agree with exact results for the 2D Hubbard model at moderate coupling. For spin systems pseudo-fermion fRG maps out phases of real frustrated magnets with thousands of couplings.

**Read next.** Part VII: from formulas to production calculations.

## Sixteen books, one chapter

:::merge
all: Effective couplings change with scale, and few of them survive at low energy.
altland 6:31.1,31.3 | teaches RG from scratch with several condensed-matter examples.
mattuck 19:31.1 | was one of the first textbooks to explain it for diagram users.
coleman 6:31.2; 16:31.1; 18:31.3 | uses scaling ideas for Fermi liquids and Kondo physics.
bruus 19:31.3 | treats instabilities in one dimension.
mahan 6:31.1 | applies scaling to the Kondo model.
agd 4:31.2 | contains the two-channel vertex analysis which Shankar turned into RG language.
martin 18:31.1 | explains NRG as a solver.
stefanucci 14:31.4 | gives the parquet structure behind the flow.
fradkin 4:31.1,31.2 | gives a new chapter to scaling and the renormalisation group.
differ: Flow towards low energy with l increasing or Λ decreasing: signs of β functions flip.
:::

**Further reading on this topic**

:::books
altland | Chapter 6 | The renormalisation group
metzner | The review | Functional RG for fermions
:::
