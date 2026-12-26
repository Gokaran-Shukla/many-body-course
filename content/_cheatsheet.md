# Cheat sheet

$\hbar=\kB=1$. Energies from $\mu$. $\ii\omega_n=(2n+1)\pi\ii T$, $\ii\nu_n=2n\pi\ii T$. All self-energies: [the Atlas](atlas.html).

## Green's functions

| | |
|---|---|
| Free | $G_0=\frac1{z-\xi_k}$, $\ G_0(\tau)=-(1-f)\ee^{-\xi\tau}$ |
| Dyson | $G^{-1}=G_0^{-1}-\Sigma$ |
| Spectral function | $A=-\frac1\pi\Im G^R\ge0$, $\int A=1$ |
| Occupation | $n=\int fA=G(\tau=0^-)$ |
| Total energy | $E=\frac12\sum\int f(\omega+\epsilon)A$ ($\omega,\epsilon$ on one scale) |
| Equilibrium | $G^<=2\pi\ii fA$, $\ G^>=-2\pi\ii(1-f)A$ |
| Local, Bethe | $G=\frac{2}{D^2}\left(z-\sqrt{z^2-D^2}\right)$ |

## Quasiparticles

| | |
|---|---|
| Energy | $E=\xi+\Re\Sigma(E)$ |
| Weight | $Z=(1-\partial_\omega\Re\Sigma)^{-1}\approx\left[1-\frac{\Im\Sigma(\ii\omega_0)}{\omega_0}\right]^{-1}$ |
| Width, lifetime | $\Gamma=-2Z\Im\Sigma=1/\tau$ |
| Mass | $\frac{m}{m^*}=Z\left(1+\frac{\partial_k\Sigma}{\partial_k\epsilon}\right)$ |
| Kramers–Kronig | $\Re\Sigma=\Sigma^\infty+\frac1\pi P\!\int\frac{\Im\Sigma(x)}{x-\omega}\dd x$ |
| Hubbard tails | $\Sigma^\infty=Un_{\bar\sigma}$, $\ \Sigma_1=U^2n_{\bar\sigma}(1-n_{\bar\sigma})$ |
| Luttinger | $n=2\sum_k\theta(\mu-\epsilon_k-\Re\Sigma(k,0))$ |

## Diagram rules (for Σ, finite temperature)

| | |
|---|---|
| Value | $(-1)^{n+F}\,2^F\sum\prod V\prod G_0$, $n$ interactions, $F$ loops |
| Sum | $\frac1\beta\sum_{\ii\omega}\int\frac{\dd^3k}{(2\pi)^3}$ for each free line |
| Keep | connected, not cut by one line |
| Calibrate | Hartree $+Vn$, Fock $-\sum Vf$ |

## Matsubara sums

| | |
|---|---|
| Density | $\frac1\beta\sum\frac{\ee^{\ii\omega_n0^+}}{\ii\omega_n-\xi}=f(\xi)$ |
| Particle–hole | $\frac{f_1-f_2}{\ii\nu+\xi_1-\xi_2}$ |
| Particle–particle | $\frac{1-f_1-f_2}{\ii\nu-\xi_1-\xi_2}$ |
| Phonon | $\frac{b+1-f}{\ii\omega-\Omega-\xi}+\frac{b+f}{\ii\omega+\Omega-\xi}$ |

## Non-equilibrium

| | |
|---|---|
| Products | $(AB)^R=A^RB^R$, $\ (AB)^<=A^RB^<+A^<B^A$ |
| Keldysh | $G^<=G^R\Sigma^<G^A$ |
| Lead | $\Sigma^<=\ii f\Gamma$, $\ \Sigma^>=-\ii(1-f)\Gamma$ |
| Current | $I_L=\frac eh\int\operatorname{Tr}[\Sigma_L^<G^>-\Sigma_L^>G^<]$ |
| Transmission | $\operatorname{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ |

## Numbers to remember

| | |
|---|---|
| Hubbard dimer | $E_0=\frac12\left(U-\sqrt{U^2+16t^2}\right)$, $\ J=\frac{4t^2}U$ |
| Electron gas | $\frac EN=\frac{2.21}{r_s^2}-\frac{0.916}{r_s}+E_c$ Ry, $\ \hbar\omega_p=\frac{47.1}{r_s^{3/2}}$ eV |
| Thermal width | 1 meV = 11.6 K; $\ \hbar/1\,\text{eV}=0.658$ fs |
| Phonons | width at high $T$: $2\pi\lambda\kB T$; $\ m^*/m=1+\lambda$ |
| Kondo | $T_K\approx\sqrt{\Gamma U/2}\;\ee^{-\pi U/8\Gamma+\pi\Gamma/2U}$ (half width Γ) |
| BCS | $T_c=1.13\,\omega_c\ee^{-1/\rho V}$, $\ 2\Delta=3.53\,T_c$ |
| Mott (DMFT, Bethe) | $U_{c1}\approx2.4D$, $U_{c2}\approx2.9D$ |

## Six tests for any Σ

Causality · Kramers–Kronig · tail · sum rule · conservation · known limit.
