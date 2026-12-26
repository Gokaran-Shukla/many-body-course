<p class="lede">Every scenario of the course on one page: the picture, the formula, what the imaginary part does, when to trust it, one line of code, and where it's derived. Keep it open while you work.</p>

**How to read it.** Solid line with an arrow: electron. Double line: dressed electron. Wavy: interaction (double wavy: screened). Dash-dotted: phonon. Dashed line to a cross: impurity or static field. $z=\omega+\ii0^+$ or $\ii\omega_n$. All one-liners are taken from the exercises and projects.

**From Σ to numbers.** Energy: solve $E=\epsilon+\Re\Sigma(E)$. Weight: $Z=(1-\partial_\omega\Re\Sigma)^{-1}$. Width: $\Gamma=-2Z\Im\Sigma$. See [[6.2]], and test every result with [[6.6]].

:::note Fingerprints: read the scenario from the shape of −Im Σ
Constant: impurities. $\omega^2$: electron–electron collisions. A step: a boson. $T$-linear width: phonons above their energy. A pole at zero: a gap, from order, pairing or Mott physics. Different at different $\mathbf k$: spin fluctuations. A power law: one dimension or a critical point.
:::


## Exact: the rest of the world is free

### Leads, baths, contacts

:::feyn
g 0 0 1.4 0
. 1.4 0
G 1.4 0 3.6 0 -0.5 bath
. 3.6 0
g 3.6 0 5 0
:::

$$\Sigma(\omega)=V\,g(\omega)\,V^\dagger$$

| | |
|---|---|
| **−Im Σ** | $\Gamma=2\pi V^2\rho_{\rm lead}$ |
| **Trust it when** | always, also next to interaction |
| **Code** | `S = V @ surface_g(z) @ V.conj().T` |
| **Learn it** | [[7.1]] · [[2.6]] |

### Static order: density wave, antiferromagnet

:::feyn
g 0 1 1.4 1 k
d 1.4 1 1.4 0
x 1.4 0
g 1.4 1 3.4 1 k+Q
d 3.4 1 3.4 0
x 3.4 0
g 3.4 1 4.8 1 k
:::

$$\Sigma(\mathbf k,\omega)=\frac{\Delta^2}{\omega-\xi_{\mathbf k+\mathbf Q}}$$

| | |
|---|---|
| **−Im Σ** | none, a pole: gap $2\Delta$ |
| **Trust it when** | mean field; add fluctuations near the transition |
| **Code** | `S = D**2 / (z - xi_kQ)` |
| **Learn it** | [[9.3]] · [[14.3]] |


## Disorder

### Weak impurities

:::feyn
g 0 2 2 2
d 0 2 1 0.8
d 2 2 1 0.8
x 1 0.8
:::

$$\Sigma=n_iu^2\,G_{\rm loc}(\omega-\Sigma)$$

| | |
|---|---|
| **−Im Σ** | $\frac{1}{2\tau}=\pi n_iu^2\rho$, no dependence on $T$ |
| **Trust it when** | $k_F\ell\gg1$ |
| **Code** | `S = ni*u**2 * G_loc(z - S)   # iterate` |
| **Learn it** | [[8.2]] · [[8.3]] |

### Strong dilute impurities, vacancies

:::feyn
g 0 2 1.1 2
g 1.1 2 2.2 2
d 0 2 1.1 0.8
d 1.1 2 1.1 0.8
d 2.2 2 1.1 0.8
x 1.1 0.8
:::

$$\Sigma=\frac{n_iu}{1-u\,G_{\rm loc}(\omega)}$$

| | |
|---|---|
| **−Im Σ** | resonances and bound states |
| **Trust it when** | any strength, small concentration |
| **Code** | `S = ni*u / (1 - u*G_loc(z))` |
| **Learn it** | [[8.4]] · [[2.4]] |

### Alloys

:::feyn
g 0 1 1 1
o 1.5 1 0.5 Σ
g 2 1 3 1
:::

$$\sum_ic_i\frac{\epsilon_i-\Sigma}{1-(\epsilon_i-\Sigma)G_{\rm loc}}=0$$

| | |
|---|---|
| **−Im Σ** | band splitting for strong disorder |
| **Trust it when** | any concentration, on-site disorder |
| **Code** | `cav = 1/G + S;  G = sum(c/(cav - e));  S = cav - 1/G` |
| **Learn it** | [[8.5]] |


## Electrons with electrons

### Hartree and Fock

:::feyn
g 0 2 1.2 2
g 1.2 2 2.4 2
w 1.2 2 1.2 1
g 1.2 1 1.2 1 0.45
g 4 2 5 2
g 5 2 7 2
g 7 2 8 2
w 5 2 7 2 0.55
:::

$$\Sigma=Vn-V\rho$$

| | |
|---|---|
| **−Im Σ** | zero: only shifts and gaps |
| **Trust it when** | weak coupling, start for all others |
| **Code** | `S = np.diag(V @ n) - V * rho` |
| **Learn it** | [[9.1]] · [[9.2]] · [[9.3]] |

### Second order (weak short-range force)

:::feyn
g 0 1.6 1 1.6
g 1 1.6 4 1.6
g 4 1.6 5 1.6
w 1 1.6 1 0.5
w 4 1.6 4 0.5
g 1 0.5 4 0.5 0.35
g 4 0.5 1 0.5 0.35
:::

$$\Sigma(\mathbf r,\tau)=U^2G(\mathbf r,\tau)^2G(\mathbf r,\beta-\tau)$$

| | |
|---|---|
| **−Im Σ** | $\propto\omega^2+(\pi T)^2$ |
| **Trust it when** | $U\lesssim W/2$ |
| **Code** | `S_rt = U**2 * g**2 * g[..., ::-1]` |
| **Learn it** | [[10.1]] · [[10.2]] · [[10.4]] |

### GW (long-range Coulomb force)

:::feyn
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
W 1 1 4 1 0.7
t 2.5 -0.4 W
:::

$$\Sigma=\ii GW,\quad W=\frac{V}{1-V\chi_0}$$

| | |
|---|---|
| **−Im Σ** | onset of plasmons, $\omega^2$ near $E_F$ |
| **Trust it when** | solids and molecules with long-range screening |
| **Code** | `S_rt = -g * W_rt` |
| **Learn it** | [[12.1]] · [[11.1]] · [[12.3]] |

### T-matrix (dilute, strong force)

:::feyn
g 0 0 1 0
g 0 1.4 1 1.4
o 1.5 0.7 0.75 T
g 2 0 3 0
g 2 1.4 3 1.4
:::

$$\Sigma(k)=\frac1\beta\sum_KT(K)G(K-k),\quad T=\frac{U}{1-U\phi}$$

| | |
|---|---|
| **−Im Σ** | small at low density |
| **Trust it when** | $k_Fa\ll1$, any $U$ |
| **Code** | `T = U / (1 + U*phi_q);  S_rt = T_rt * g[..., ::-1]` |
| **Learn it** | [[13.1]] · [[13.2]] |

### Spin fluctuations (near magnetism)

:::feyn
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
W 1 1 4 1 0.7
t 2.5 -0.4 χˢ
:::

$$\Sigma=\sum_qU^2\left[\tfrac32\chi_s+\tfrac12\chi_c-\chi_0\right]G$$

| | |
|---|---|
| **−Im Σ** | large at hot spots |
| **Trust it when** | weak to intermediate $U$ |
| **Code** | `V = U**2*(1.5*c0/(1-U*c0) + .5*c0/(1+U*c0) - c0)` |
| **Learn it** | [[14.1]] · [[14.3]] · [[14.5]] |

### Beyond GW: vertex corrections

:::feyn
g 0 1 1 1
G 1 1 3.2 1
o 3.6 1 0.42 Γ
g 4 1 5 1
W 1 1 3.6 0.6 0.8
:::

$$\Sigma=\ii GW\Gamma$$

| | |
|---|---|
| **−Im Σ** | may turn negative if diagrams are chosen carelessly |
| **Trust it when** | when self-screening or excitons matter |
| **Code** | `# complete the square to keep A >= 0` |
| **Learn it** | [[15.1]] · [[15.6]] |


## Electrons with bosons

### Phonons in a metal

:::feyn
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
p 1 1 4 1 0.7
:::

$$-\Im\Sigma=\pi\int\alpha^2F(\Omega)\left[2b+f(\Omega+\omega)+f(\Omega-\omega)\right]\dd\Omega$$

| | |
|---|---|
| **−Im Σ** | step at $\omega_{ph}$; $\pi\lambda k_BT$ at high $T$ |
| **Trust it when** | $\hbar\omega_D\ll E_F$ (Migdal) |
| **Code** | `im = -np.pi*h*sum(a2F*(2*b + f(Om+w) + f(Om-w)))` |
| **Learn it** | [[16.1]] · [[16.2]] · [[16.3]] |

### Phonons in a semiconductor

:::feyn
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
p 1 1 4 1 0.7
g 7 1.4 8.2 1.4
. 8.2 1.4
g 8.2 1.4 9.4 1.4
p 8.2 1.4 8.2 1.4 0.5
:::

$$\Delta E_n=\sum_{\mathbf q}\left[\text{Fan}+\text{DW}\right]\left(b_{\mathbf q}+\tfrac12\right)$$

| | |
|---|---|
| **−Im Σ** | from emission and absorption |
| **Trust it when** | adiabatic; zero-point part included |
| **Code** | `E = E0 - a*(1 + 2/np.expm1(Th/T))` |
| **Learn it** | [[16.4]] · [[16.5]] |

### One electron, many bosons (polaron)

:::feyn
g 0 2 1 2
g 1 2 5 2
g 5 2 6 2
p 1 2 4 2 0.55
p 2 2 5 2 0.55
:::

$$\Sigma=\cfrac{g^2\bar g_0(\omega-\Omega)}{1-\cfrac{2g^2\bar g_0\bar g_0}{1-\cdots}}\quad\text{or}\quad G=G_0\ee^{C(t)}$$

| | |
|---|---|
| **−Im Σ** | none below the first boson |
| **Trust it when** | empty band; any coupling, approximately |
| **Code** | `for n in range(N,0,-1): s = n*g*g/(1/g0(w-n*Om) - s)` |
| **Learn it** | [[17.1]] · [[17.2]] · [[17.4]] |

### Superconductor

:::feyn
g 6.5 1 7.5 1
. 7.5 1
g 9 1 7.5 1
g 9 1 10.5 1
. 10.5 1
g 11.5 1 10.5 1
p 7.5 1 10.5 1 0.7
t 9 1.45 F
:::

$$\hat\Sigma=(1-Z)\ii\omega_n+\phi\tau_1\ \Rightarrow\ \Sigma_{\rm eff}=\frac{\Delta^2}{\omega+\xi_{\mathbf k}}$$

| | |
|---|---|
| **−Im Σ** | none inside the gap |
| **Trust it when** | Migdal–Eliashberg |
| **Code** | `S = D**2 / (z + xi)` |
| **Learn it** | [[18.1]] · [[18.2]] · [[18.3]] |


## Strong correlation

### Metal near the Fermi level (exact form)

:::feyn
g 0 1 1 1
o 1.5 1 0.5 Σ
g 2 1 3 1
:::

$$\Sigma=\Sigma_0+\left(1-\tfrac1Z\right)\omega-\ii C\left[\omega^2+(\pi T)^2\right]$$

| | |
|---|---|
| **−Im Σ** | $\omega^2$ and $T^2$ |
| **Trust it when** | any Fermi liquid; Luttinger's theorem |
| **Code** | `Z = 1/(1 - S[0].imag/w0)` |
| **Learn it** | [[19.1]] · [[19.2]] |

### Magnetic impurity, quantum dot

:::feyn
G 0 1 1.6 1 0.4 bath
o 2 1 0.4 U
G 2.4 1 4 1 0.4 bath
:::

$$G_d=\frac{1}{\omega-\epsilon_d-\Delta(\omega)-\Sigma_U(\omega)}$$

| | |
|---|---|
| **−Im Σ** | zero at $\omega=0$, $T=0$: Kondo peak |
| **Trust it when** | NRG or CT-QMC for strong $U$; second order for weak |
| **Code** | `TK = np.sqrt(G*U/2)*np.exp(-np.pi*U/8/G + np.pi*G/2/U)` |
| **Learn it** | [[20.1]] · [[20.2]] · [[20.5]] |

### Correlated solid (DMFT)

:::feyn
o 1.2 1.2 0.35 U
G 1.55 1.2 3.4 1.2 -0.5 bath 𝒢
:::

$$\Sigma_{ij}(\omega)=\delta_{ij}\Sigma_{\rm imp}[\mathcal G],\quad\mathcal G^{-1}=G_{\rm loc}^{-1}+\Sigma$$

| | |
|---|---|
| **−Im Σ** | pole at $\omega=0$ in the Mott state |
| **Trust it when** | local physics, many neighbours |
| **Code** | `weiss = 1/(1/G + S);  S = solver(weiss, U)` |
| **Learn it** | [[21.2]] · [[21.4]] · [[21.6]] |

### Short-range order, pseudogap

:::feyn
o 0.6 0.6 0.3 U
o 1.8 0.6 0.3 U
o 0.6 1.8 0.3 U
o 1.8 1.8 0.3 U
g 0.9 0.6 1.5 0.6
g 1.8 0.9 1.8 1.5
g 1.5 1.8 0.9 1.8
g 0.6 1.5 0.6 0.9
:::

$$\hat G^{-1}=\hat G_c^{-1}-\hat T(\tilde{\mathbf k}),\qquad\Sigma\approx\frac{\Delta_{\mathbf k}^2}{\omega+\xi^0_{\mathbf k}}$$

| | |
|---|---|
| **−Im Σ** | large near $(\pi,0)$ |
| **Trust it when** | clusters: up to their size; vertices: long range |
| **Code** | `G = inv(inv(Gc) - T(k))` |
| **Learn it** | [[22.2]] · [[22.3]] · [[22.4]] |

### Localised shells, atomic limit

:::feyn
g 0 1 1 1
o 1.6 1 0.6 atom
g 2.2 1 3.2 1
:::

$$\Sigma=Un_{\bar\sigma}+\frac{U^2n_{\bar\sigma}(1-n_{\bar\sigma})}{\omega+\mu-U(1-n_{\bar\sigma})}$$

| | |
|---|---|
| **−Im Σ** | none: two sharp bands |
| **Trust it when** | $U\gg W$ or high $T$ |
| **Code** | `S = U*n + U*U*n*(1-n)/(z + mu - U*(1-n))` |
| **Learn it** | [[23.1]] · [[23.3]] |

### Kondo lattice, heavy electrons

:::feyn
g 0 1 1.2 1 c
d 1.2 1 1.2 0.2
x 1.2 0.2
G 1.2 1 3 1 0 f
d 3 1 3 0.2
x 3 0.2
g 3 1 4.2 1 c
:::

$$\Sigma_c=\frac{V^2}{\omega-\lambda}$$

| | |
|---|---|
| **−Im Σ** | none in mean field |
| **Trust it when** | large $N$, $T<T_K$ |
| **Code** | `S = V**2 / (z - lam)` |
| **Learn it** | [[23.4]] |

### One dimension

:::feyn
g 0 1 1.5 1
t 2 1 ≠
g 2.5 1 4 1
:::

$$G\sim x^{-1-\gamma},\quad\gamma=\tfrac12\left(K+K^{-1}\right)-1$$

| | |
|---|---|
| **−Im Σ** | no quasiparticle pole at all |
| **Trust it when** | below the bandwidth |
| **Code** | `# don't expand Sigma: bosonise` |
| **Learn it** | [[24.1]] · [[24.3]] |


## Out of equilibrium

### Bias, pulse, quench: any self-energy

:::feyn
g 0 1 5 1
g 5 1.5 0 1.5
t 2.5 0.6 −
t 2.5 2 +
:::

$$G^<=G^R\Sigma^<G^A,\qquad\Sigma^<=\Sigma[G^<,G^>]$$

| | |
|---|---|
| **−Im Σ** | $\Sigma^>-\Sigma^<$: in and out rates |
| **Trust it when** | same diagrams as above, with Langreth's rules |
| **Code** | `Gl = GR @ Sl @ GR.conj().T` |
| **Learn it** | [[26.3]] · [[27.1]] · [[28.1]] |

### Inelastic transport with a vibration

:::feyn
g 0 1 1 1
. 1 1
G 1 1 4 1
. 4 1
g 4 1 5 1
p 1 1 4 1 0.7
:::

$$\Sigma^{\gtrless}(\omega)=g^2\left[(b+1)G^{\gtrless}(\omega\mp\Omega)+bG^{\gtrless}(\omega\pm\Omega)\right]$$

| | |
|---|---|
| **−Im Σ** | opens at $eV=\hbar\Omega$ |
| **Trust it when** | self-consistent Born; check $I_L=-I_R$ |
| **Code** | `Sl = g*g*((b+1)*shift(Gl, m) + b*shift(Gl, -m))` |
| **Learn it** | [[27.2]] |


## Bosons

### Condensed bosons

:::feyn
d 0 1 1 1
x 0 1
o 1.5 1 0.5 g
g 2 1 3.2 0.4
g 2 1 3.2 1.6
:::

$$\Sigma_{11}=2gn_0,\ \Sigma_{12}=gn_0,\quad\mu=\Sigma_{11}(0)-\Sigma_{12}(0)$$

| | |
|---|---|
| **−Im Σ** | decay of phonons, $k^5$ |
| **Trust it when** | $na^3\ll1$ |
| **Code** | `E = np.sqrt(eps*(eps + 2*g*n))` |
| **Learn it** | [[30.2]] · [[30.5]] |


## Constraints and emergent fields

### Spins as Schwinger bosons

:::feyn
g 0 1 1.4 1
o 1.9 1 0.5 λ, Q
g 2.4 1 3.8 1
:::

$$\Sigma=\begin{pmatrix}\lambda&-Q\gamma_{\mathbf k}\\-Q\gamma_{\mathbf k}&\lambda\end{pmatrix},\qquad\omega=\sqrt{\lambda^2-Q^2\gamma_{\mathbf k}^2}$$

| | |
|---|---|
| **−Im Σ** | none at large $N$; $\frac1N$ corrections give lifetimes |
| **Trust it when** | short-range order, magnets in 2D at $T>0$ |
| **Code** | `w = np.sqrt(lam**2 - (Q*gamma)**2)` |
| **Learn it** | [[35.5]] · [[35.3]] |

### Fermions and a gauge field

:::feyn
g 0 1 1 1
. 1 1
G 1 1 3.4 1
. 3.4 1
g 3.4 1 4.4 1
w 1 1 3.4 1 0.7
:::

$$\Sigma(\omega)\sim\omega^{2/3}\ \text{(short range)},\qquad\omega\ln\omega\ \text{(Coulomb)}$$

| | |
|---|---|
| **−Im Σ** | larger than ω: no quasiparticle |
| **Trust it when** | half-filled Landau level, spinon Fermi surface; gauge-invariant quantities are safer |
| **Code** | `S = -1j * C * abs(w)**(2/3)` |
| **Learn it** | [[36.2]] · [[35.6]] |

### Topology from the static self-energy

:::feyn
g 0 1 1.4 1
o 1.9 1 0.5 Σ(0)
g 2.4 1 3.8 1
:::

$$H_{\text{top}}(\mathbf k)=H_0(\mathbf k)+\Sigma(0,\mathbf k)$$

| | |
|---|---|
| **−Im Σ** | zero at $\omega=0$ in an insulator |
| **Trust it when** | gapped, $\Sigma(0)$ finite, no topological order |
| **Code** | `C = chern(H0 + S0)` |
| **Learn it** | [[36.1]] |


## Not sure which one?

:::widget chooser
:::

Module 34 compares nine of them on the same system: [[34.2]].
