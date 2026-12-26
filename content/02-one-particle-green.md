---
title: "Green's Functions of One Particle"
part: Part I · The Tools
focus: ★★★ Core
time: 7 h
summary: Propagation without interaction. The resolvent and its poles; retarded and advanced functions; density of states; chains, lattices and the Bethe lattice; the pinball picture of repeated scattering and the first Dyson equation; one impurity solved exactly, bound states and resonances; removing part of a system and the first self-energy; and recursion. Project - surface and bulk of a semi-infinite system by decimation.
tag: How a single particle gets from here to there, and how to add an obstacle to a problem already solved.
first: 1,2,4,5
---

Before interacting electrons, learn the tool on a single one. All ideas of the course appear here in their simplest form: poles are energies, imaginary parts are lifetimes, and repeated scattering adds up to a Dyson equation with a self-energy.

:::start
plain: Clap your hands in a cave and listen. From the echo you learn the shape of the cave. A Green's function is the echo: poke the system at one point and record what arrives at another.
can: read energies and densities of states from a Green's function
can: solve the problem of one impurity on a lattice exactly
can: eliminate part of a system and keep its effect as a self-energy
words: Green's function, resolvent, retarded function, local density of states, T-matrix, bound state, resonance, Bethe lattice, decimation
:::

## 2.1 The resolvent

For a one-particle Hamiltonian $H$ define

$$G(z)=\frac1{z-H}=\sum_n\frac{\ket{n}\bra{n}}{z-E_n}.$$

It's a matrix that depends on a complex number $z$. **Poles are the energies** and residues the wave functions. On the real axis one has to say from which side one comes: the **retarded** function $G^R(\omega)=G(\omega+\ii0^+)$ describes a particle after it was put in, the advanced one $G^A=G(\omega-\ii0^+)$ runs backwards. In time,

$$G^R(t)=-\ii\theta(t)\,\ee^{-\ii Ht}.$$

Using $\frac1{x+\ii0^+}=P\frac1x-\ii\pi\delta(x)$, the **density of states** at site $i$ is

$$\rho_i(\omega)=-\frac1\pi\Im G^R_{ii}(\omega)=\sum_n|\langle i|n\rangle|^2\,\delta(\omega-E_n).$$

In numerical work $0^+$ is a small number $\eta$, and each level becomes a peak of width $\eta$. Choose $\eta$ larger than the level spacing if you want a smooth curve.

:::quiz single
A calculated density of states shows many sharp spikes instead of a smooth band. What do you do?
- [ ] Nothing, bands are always spiky
- [x] Raise $\eta$ or take a larger system, so that $\eta$ exceeds the level spacing
- [ ] Lower $\eta$
- [ ] Take the real part
> The spikes are the discrete levels of a finite system. $\eta$ must be larger than their distance and smaller than the features you want to see.
:::

## 2.2 Lattices

For a lattice $H$ is diagonal in momentum: $G(\mathbf k,z)=\frac1{z-\epsilon_{\mathbf k}}$. Local functions are averages over the zone. Known results, with $\eta\to0^+$:

| Lattice | $G_{ii}(z)$ | Density of states |
|---|---|---|
| Chain, $\epsilon=-2t\cos k$ | $1/\sqrt{z^2-4t^2}$ | $1/\pi\sqrt{4t^2-\omega^2}$, peaks at the edges |
| Square | elliptic integral | logarithmic peak in the middle |
| Bethe, half width $D$ | $\frac{2}{D^2}\left(z-\sqrt{z^2-D^2}\right)$ | semicircle $\frac{2}{\pi D^2}\sqrt{D^2-\omega^2}$ |

The square root needs care: choose the branch with $G\to1/z$ for large $z$. Writing $\sqrt{z-D}\sqrt{z+D}$ does it automatically in the upper half plane. The **Bethe lattice**, a tree where every site has infinitely many neighbours, has the simplest formulas and is the standard testing ground.

## 2.3 Pinball

Split $H=H_0+V$. The identity $\frac1{z-H}=\frac1{z-H_0}+\frac1{z-H_0}V\frac1{z-H}$ is the **Dyson equation**

$$G=G_0+G_0VG=G_0+G_0VG_0+G_0VG_0VG_0+\cdots$$

Read it as a story: the particle travels freely, or freely and hits $V$ once, or twice, and so on. Mattuck calls this the pinball game.

:::feyn The particle meets the obstacle no times, once, twice, …
G 0 0 1.6 0
t 2 0 =
g 2.4 0 4 0
t 4.4 0 +
g 4.8 0 6 0
g 6 0 7.2 0
d 6 0 6 -1.1
x 6 -1.1
t 7.6 0 +
g 8 0 9 0
g 9 0 10 0
g 10 0 11 0
d 9 0 9 -1.1
x 9 -1.1
d 10 0 10 -1.1
x 10 -1.1
t 11.5 0 + …
:::

## 2.4 One impurity, exactly

Let $V=v\ket0\bra0$ act on a single site. The series is geometric:

$$G=G_0+G_0\ket0\,T(z)\,\bra0G_0,\qquad\boxed{\;T(z)=\frac{v}{1-v\,G_{00}(z)}\;}$$

$T$ is the **T-matrix**: the full effect of one obstacle, all repeated hits included. Where $1=vG_{00}(E)$ outside the band, there is a **bound state**. Inside the band a small $|1-vG_{00}|$ gives a **resonance**.

In one and two dimensions $G_{00}$ diverges at the band edge, and any attraction binds. In three dimensions it stays finite and a minimum strength is needed.

:::widget chain
:::

:::exercise Bound state on a chain
Write `impurity_dos(w, v, eta)` for the local density of states at the impurity of an infinite chain with $t=1$, and `bound(v)` for the energy of the bound state from $1=v\,G_{00}(E)$.

```python starter
import numpy as np

def g00(z):
    return 1 / (np.sqrt(z - 2) * np.sqrt(z + 2))

def impurity_dos(w, v, eta=1e-3):
    return -g00(w + 1j * eta).imag / np.pi

def bound(v):
    return v
```

```python solution
import numpy as np

def g00(z):
    return 1 / (np.sqrt(z - 2) * np.sqrt(z + 2))

def impurity_dos(w, v, eta=1e-3):
    g = g00(np.asarray(w) + 1j * eta)
    return -(g / (1 - v * g)).imag / np.pi

def bound(v):
    return np.sign(v) * np.sqrt(4 + v**2)
```

```python tests
import numpy as np
w = np.linspace(-6, 6, 240001)
check_close(np.sum(impurity_dos(w, 0.0)) * (w[1] - w[0]), 1, "one state per site without the impurity", tol=3e-3)
check_close(np.sum(impurity_dos(w, 1.5)) * (w[1] - w[0]), 1, "and with it", tol=3e-3)
check_close(w[np.argmax(impurity_dos(w, 1.5))], bound(1.5), "the bound state is the highest peak", tol=1e-3)
N = 401; H = -np.eye(N, k=1) - np.eye(N, k=-1); H[200, 200] = -0.7
check_close(np.linalg.eigvalsh(H)[0], bound(-0.7), "compare with a long finite chain", tol=1e-6)
```

**Line by line.**

- $G_{00}^{\rm imp}=\frac{g}{1-vg}$ is the series summed up at the impurity site itself.
- For $E>2$: $1=v/\sqrt{E^2-4}$ gives $E=\sqrt{4+v^2}$. The sign follows $v$.
- The total weight stays 1. The impurity only moves states.
:::

:::quiz single
In which dimension can a weak attractive impurity fail to bind an electron at the band bottom?
- [ ] None
- [x] Three
- [ ] Two
- [ ] One
> $G_{00}$ at the band edge is finite in three dimensions, so $1=vG_{00}$ needs a minimum $v$. In one and two dimensions it diverges.
:::

## 2.5 The first self-energy

Divide a system into a part $A$ you care about and a rest $B$:

$$H=\begin{pmatrix}H_A&V\\V^\dagger&H_B\end{pmatrix}.$$

Solve the block equations for $G_{AA}$:

$$\boxed{\;G_{AA}(z)=\frac{1}{z-H_A-\Sigma(z)},\qquad\Sigma(z)=V\frac{1}{z-H_B}V^\dagger\;}$$

**The rest of the world has become a self-energy.** Nothing is approximated. But a new feature appears: $\Sigma$ depends on $z$. Leaving $A$, spending time in $B$ and coming back takes time, and memory in time is dependence on frequency. If $B$ has a continuous spectrum, $\Sigma$ has an imaginary part: the particle can leave for good.

Every self-energy in this course has this meaning, including those from interactions, where $B$ is the space of states with extra excitations.

:::feyn The particle leaves A, moves in the rest B, and returns
g 0 0 1.4 0 A
. 1.4 0
G 1.4 0 3.4 0 -0.45 B
. 3.4 0
g 3.4 0 4.8 0 A
:::

:::quiz multi
What follows from the formula $\Sigma=V(z-H_B)^{-1}V^\dagger$?
- [x] $\Sigma$ falls as $1/z$ at high frequency
- [x] $\Im\Sigma(\omega+\ii0^+)\le0$
- [ ] $\Sigma$ is a constant
- [x] Its poles are the energies of the isolated part $B$
> The second property expresses that probability can only leak out. Both the tail and the sign serve as tests for numerical self-energies.
:::

## 2.6 Peeling an onion

For a chain cut in the middle, the end site of the right half has the function $g$. Removing one site leaves the same half-chain. So $g=\frac1{z-t^2g}$, a quadratic equation with the solution

$$g(z)=\frac{z-\sqrt{z^2-4t^2}}{2t^2}.$$

This is the **surface Green's function**, a semicircle. The bulk site has two such halves attached: $G=\frac1{z-2t^2g}=\frac{1}{\sqrt{z^2-4t^2}}$, as in the table. For layers with matrices $H_0$, $T$ the same trick with repeated doubling (**decimation**) converges in some 10 to 20 steps even for tiny $\eta$. It's the standard way to describe leads and surfaces.

:::exercise Decimation
Write `surface_g(z, H0, T, n)` with the doubling algorithm: start with $\epsilon_s=\epsilon=H_0$, $a=T$, $b=T^\dagger$. In each step with $g=(z-\epsilon)^{-1}$: $\epsilon_s\mathrel{+}=a\,g\,b$, $\epsilon\mathrel{+}=a\,g\,b+b\,g\,a$, $a\to a\,g\,a$, $b\to b\,g\,b$. Return $(z-\epsilon_s)^{-1}$.

```python starter
import numpy as np

def surface_g(z, H0, T, n=30):
    g = np.linalg.inv(z * np.eye(len(H0)) - H0)
    for _ in range(n):
        g = np.linalg.inv(z * np.eye(len(H0)) - H0 - T @ g @ T.conj().T)
    return g
```

```python solution
import numpy as np

def surface_g(z, H0, T, n=30):
    I = np.eye(len(H0))
    es, e = np.array(H0, complex), np.array(H0, complex)
    a, b = np.array(T, complex), np.array(T, complex).conj().T
    for _ in range(n):
        g = np.linalg.inv(z * I - e)
        agb, bga = a @ g @ b, b @ g @ a
        es, e = es + agb, e + agb + bga
        a, b = a @ g @ a, b @ g @ b
    return np.linalg.inv(z * I - es)
```

```python tests
import numpy as np
z = 0.3 + 1e-6j
exact = (z - np.sqrt(z - 2) * np.sqrt(z + 2)) / 2
check_close(surface_g(z, np.zeros((1, 1)), -np.eye(1))[0, 0], exact, "semi-infinite chain with a tiny eta", tol=1e-6)
H0 = np.array([[0, 1.0], [1, 0]]); T = np.array([[0.0, 0], [1.6, 0]])
g = surface_g(1e-4j, H0, T)
check(abs(g[0, 0]) > 1e3, "a dimerised chain with a weak first bond has a zero-energy end state")
```

**Line by line.**

- After $n$ steps the algorithm has summed $2^n$ layers. The starter's simple iteration adds one layer per step and would need about $1/\eta$ steps.
- The second test is the Su–Schrieffer–Heeger model: a topological end state shows up as a pole at zero energy.
:::

:::quiz single
Why does the doubling algorithm beat simple iteration for a lead?
- [ ] It needs no broadening at all
- [ ] It avoids matrix inversion
- [x] After $n$ steps it has included $2^n$ layers instead of $n$
- [ ] It uses less memory
> With a small broadening an electron travels through many thousand layers before it decays. Twenty doublings cover a million layers.
:::

## This module on one page

- $G(z)=(z-H)^{-1}$. Poles are energies, $-\Im G/\pi$ is the density of states.
- $G=G_0+G_0VG$ sums repeated scattering.
- One impurity: $T=v/(1-vG_{00})$.
- Eliminating a part gives $\Sigma=V(z-H_B)^{-1}V^\dagger$, exact and energy-dependent.
- Surfaces and leads by decimation.

| Common mistake | Better |
|---|---|
| Wrong branch of the square root | Check $G\to1/z$ and $\Im G<0$ |
| $\eta$ below the level spacing | Match $\eta$ to the size |

## Challenge questions

**1.** Why does a resonance have a Lorentzian shape?

:::answer
Near the energy $E_r$ with $\Re[1-vG_{00}(E_r)]=0$ expand: $1-vG_{00}\approx a(\omega-E_r)+\ii b$. Then $T\propto\frac{1}{\omega-E_r+\ii b/a}$, a complex pole at $E_r-\ii\Gamma/2$ with $\Gamma=2b/a$. In time this is an exponential decay with rate $\Gamma$.
:::

**2.** What does $\Sigma$ for part $A$ look like if $B$ is a single level?

:::answer
$\Sigma=\frac{|V|^2}{z-E_B}$: one pole. $G_{AA}$ then has two poles, the bonding and antibonding combinations. The Mott insulator (module 23) and the superconductor (module 18) have self-energies of just this form.
:::

## Plan your project: surface and bulk

Compute the density of states at the surface and in the bulk of a square lattice cut along (10), layer by layer, for every $k_\parallel$. Compare with the exact bulk value, find the difference in width, and place an adatom on the surface to get its embedding self-energy.

**Plan before you code.** For fixed $k_\parallel$ the problem is a chain with on-site energy $-2t\cos k_\parallel$. Use the analytic $g$. Average over $k_\parallel$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

k = (np.arange(4000) + 0.5) * np.pi / 4000            # k parallel to the surface, 0..pi
root = lambda z: np.sqrt(z - 2) * np.sqrt(z + 2)

def surface_and_bulk(w, eta=5e-3):
    z = w + 1j * eta + 2 * np.cos(k)                  # energy measured from the chain's centre
    gs = (z - root(z)) / 2                            # surface site
    layer2 = 1 / (z - gs - 1 / z)                     # second layer: half-infinite below, one site above
    return gs, layer2, 1 / root(z)

w = np.linspace(-5, 5, 1001)
rho = np.array([[-np.mean(g).imag / np.pi for g in surface_and_bulk(x)] for x in w])
dw = w[1] - w[0]
print("            surface   2nd layer   bulk")
print("total weight ", *[f"{v:8.4f}" for v in rho.sum(0) * dw])
m2 = (rho * w[:, None] ** 2).sum(0) * dw
print("second moment", *[f"{v:8.4f}" for v in m2], "  (number of neighbours: 3, 4, 4)")
print("value at w=0 ", *[f"{v:8.4f}" for v in rho[500]])

V = 0.4                                               # adatom level on top of one surface site
def adatom(x, e=1.0, eta=5e-3):
    g = np.mean(surface_and_bulk(x, eta)[0])
    S = V**2 * g
    return S, -(1 / (x + 1j * eta - e - S)).imag / np.pi
A = np.array([adatom(x)[1] for x in w])
top = w[np.argmax(A)]
S = adatom(1.0)[0]
print(f"adatom level at 1.0: self-energy {S.real:+.4f} {S.imag:+.4f} i, peak at {top:.2f}, golden-rule width {2*abs(S.imag):.4f}")
half = w[A > A.max() / 2]
print(f"measured full width at half maximum: {half[-1]-half[0]:.3f}")
```

The program prints:

```text
            surface   2nd layer   bulk
total weight    0.9993   0.9992   0.9992
second moment   3.0089   4.0059   4.0057   (number of neighbours: 3, 4, 4)
value at w=0    0.2022   0.2686   0.4089
adatom level at 1.0: self-energy +0.0349 -0.0912 i, peak at 1.04, golden-rule width 0.1825
measured full width at half maximum: 0.190
```

**Line by line.**

- For each $k_\parallel$ the lattice is a stack of chains, and `gs` is the exact surface function.
- `layer2` is attached to the half-infinite rest and to a single site above it: module 2.5 used twice.
- The second moment of the density of states equals $\sum_jt_{ij}^2$, the number of neighbours: 3 at the surface, 4 below. (The finite $\eta$ adds a little.) Surface bands are *narrower*, so correlation is stronger at surfaces.
- The van Hove peak at $\omega=0$ is present in the bulk and washed out at the surface.
- The adatom's width agrees with $2|\Im\Sigma|$: Fermi's golden rule is the imaginary part of a self-energy.
:::

**Going further.** Do the same for a honeycomb ribbon with a zigzag edge and find the flat edge band.

## The research frontier

Recursive Green's functions with millions of orbitals describe real nanowires and memory cells. Machine-learned tight-binding Hamiltonians now provide the input with nearly first-principles quality.

**Read next.** Module 3: the same function for interacting particles.

## Sixteen books, one chapter

:::merge
all: G is the resolvent. Its poles are energies, and obstacles are included by a Dyson equation.
economou 1:2.1; 2:2.1; 3:2.1,2.2; 4:2.3; 5:2.2,2.6; 6:2.4 | devotes its first half to this, with every lattice worked out. It is the main source here.
mattuck 1:2.3; 2:2.3; 3:2.3,2.4 | invents the pinball game, first classical and then quantum.
bruus 8:2.1,2.4; 12:2.3 | is short and leads directly to many particles.
mahan 4:2.4 | treats potential scattering as an exactly solvable model.
stefanucci 2:2.5 | uses the embedding idea from the start.
martin 7:2.5 | shows how eliminating degrees of freedom creates a self-energy.
wen 4:2.2 | uses free fermions to discuss response and topology.
differ: Sign and prefactor. Some define G as 1/(H − z). Economou uses 1/(z − H), as here.
:::

**Further reading on this topic**

:::books
economou | Chapters 1 to 6 | The complete one-particle theory
mattuck | Chapters 2 and 3 | The pinball picture
:::
