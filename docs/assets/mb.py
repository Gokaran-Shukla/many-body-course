"""mb: the small many-body library used by the course (NumPy only, units hbar = kB = 1).

Every function is short on purpose: read it, change it, and check it against the module that derives it.
"""
import numpy as np

PI = np.pi


# ---------------------------------------------------------------- statistics and Matsubara tools
def fermi(e, beta):
    return 0.5 * (1 - np.tanh(np.clip(beta * np.asarray(e, float) / 2, -300, 300)))


def bose(e, beta):
    e = np.asarray(e, float)
    return 1 / np.expm1(np.clip(beta * e, -500, 500))


def matsubara(beta, n, kind="fermion"):
    """The first n non-negative Matsubara frequencies (real numbers w_n; use 1j * w_n as argument)."""
    k = np.arange(n)
    return (2 * k + (1 if kind == "fermion" else 0)) * PI / beta


def iw_to_tau(Giw, beta, ntau, tail=1.0):
    """G(tau) on ntau + 1 points in [0, beta] from G(i w_n), n >= 0, for G(-iw) = conj G(iw). The tail/(iw) part is done exactly."""
    wn = matsubara(beta, len(Giw))
    tau = np.linspace(0, beta, ntau + 1)
    d = Giw - tail / (1j * wn)
    ph = np.exp(-1j * np.outer(tau, wn))
    return tau, 2 / beta * (ph @ d).real - tail / 2


def tau_to_iw(Gt, beta, n):
    """G(i w_n) from G(tau) on an even grid: the piecewise-linear interpolation is transformed exactly."""
    N = len(Gt) - 1
    h, wn = beta / N, matsubara(beta, n)
    tau = np.linspace(0, beta, N + 1)
    x = wn * h
    a = 2 * (1 - np.cos(x)) / (wn**2 * h)                          # weight of the inner points
    e0 = (1j * x + 1 - np.exp(1j * x)) / (wn**2 * h)               # weight of tau = 0
    s = np.exp(1j * np.outer(wn, tau[1:-1])) @ np.asarray(Gt[1:-1], complex)
    return a * s + e0 * Gt[0] - np.conj(e0) * Gt[-1]


# ---------------------------------------------------------------- real frequency
def spectral(G):
    return -np.imag(G) / PI


def green(z, e, sigma=0.0):
    return 1 / (z - e - sigma)


def bethe(z, D=1.0):
    """Local Green's function of the infinite Bethe lattice (semicircular band of half width D)."""
    z = np.asarray(z, complex)
    s = np.sqrt(z - D) * np.sqrt(z + D)
    return 2 * (z - s) / D**2


def kk_real(w, im):
    """Real part of a retarded function from its imaginary part on an even grid (Kramers-Kronig, the Maclaurin rule)."""
    w, im = np.asarray(w, float), np.asarray(im, float)
    h, n = w[1] - w[0], len(w)
    i = np.arange(n)
    d = i[:, None] - i[None]
    odd = d % 2 != 0
    K = np.zeros((n, n))
    K[odd] = -1 / (d[odd] * h)
    return 2 * h / PI * (K @ im)


def pade(z, u, zz):
    """Continued-fraction (Pade) continuation of the values u at the points z to the points zz (Vidberg-Serene)."""
    z, g = np.asarray(z, complex), np.asarray(u, complex).copy()
    a = np.empty(len(z), complex)
    for k in range(len(z)):
        a[k] = g[k]
        if k + 1 < len(z):
            g[k + 1:] = (a[k] - g[k + 1:]) / ((z[k + 1:] - z[k]) * g[k + 1:])
    zz = np.asarray(zz, complex)
    r = np.ones_like(zz)
    for k in range(len(z) - 1, 0, -1):
        r = 1 + a[k] * (zz - z[k - 1]) / r
    return a[0] / r


# ---------------------------------------------------------------- exact diagonalisation of small systems
def fock(n):
    """Annihilation operators c_0 ... c_{n-1} as dense 2^n x 2^n matrices (Jordan-Wigner signs included)."""
    a, z, one = np.array([[0.0, 1], [0, 0]]), np.diag([1.0, -1]), np.eye(2)
    ops = []
    for k in range(n):
        m = np.eye(1)
        for j in range(n):
            m = np.kron(m, z if j < k else a if j == k else one)
        ops.append(m)
    return ops


def lehmann(H, A, B, z, beta):
    """<<A; B>>(z) for fermionic operators by the Lehmann sum; z complex (scalar or array)."""
    e, v = np.linalg.eigh(H)
    p = np.exp(-beta * (e - e[0]))
    p /= p.sum()
    a, b = v.conj().T @ A @ v, v.conj().T @ B @ v
    w = (a * b.T) * (p[:, None] + p[None])                         # <m|A|n><n|B|m> (p_m + p_n)
    keep = np.abs(w) > 1e-13
    d = (e[None] - e[:, None])[keep]
    z = np.atleast_1d(np.asarray(z, complex))
    r = (w[keep][None] / (z[:, None] - d[None])).sum(1)
    return r if r.size > 1 else r[0]


def hubbard(hop, U, mu=0.0):
    """Hubbard Hamiltonian for a hopping matrix. Orbitals 0..L-1 are spin up, L..2L-1 spin down."""
    L = len(hop)
    c = fock(2 * L)
    n = [x.T @ x for x in c]
    H = sum(hop[i][j] * c[i + s * L].T @ c[j + s * L] for i in range(L) for j in range(L) for s in (0, 1) if hop[i][j] != 0)
    H = H + sum(U * n[i] @ n[i + L] for i in range(L)) - mu * sum(n)
    return H, c


def dimer_sigma(z, U, t=1.0, beta=200.0, mu=None, bonding=True, hartree=False):
    """Exact self-energy of the bonding (or antibonding) orbital of the Hubbard dimer, from exact diagonalisation."""
    mu = U / 2 if mu is None else mu
    H, c = hubbard([[0, -t], [-t, 0]], U, mu)
    s = 1 if bonding else -1
    k = (c[0] + s * c[1]) / np.sqrt(2)
    G = lehmann(H, k, k.T, z, beta)
    S = np.atleast_1d(z) + mu + s * t - 1 / G
    if not hartree:
        e, v = np.linalg.eigh(H)
        p = np.exp(-beta * (e - e[0])); p /= p.sum()
        S = S - U * np.sum(p * np.einsum("mi,mn,ni->i", v, c[2].T @ c[2], v))
    return S if S.size > 1 else S[0]


def sigma2_dimer(z, U, t=1.0, beta=10.0, bonding=True):
    """Second-order self-energy of the half-filled Hubbard dimer (bare G), without the Hartree part."""
    e = {0: -t, 1: t}
    f = lambda k: fermi(e[k], beta)
    s = 0
    for a in (0, 1):
        for b in (0, 1):
            c = (a + b + (0 if bonding else 1)) % 2          # momentum conservation, k = 0 or pi
            w = f(a) * f(b) * (1 - f(c)) + (1 - f(a)) * (1 - f(b)) * f(c)
            s = s + w / (z - e[a] - e[b] + e[c])
    return U**2 / 4 * s
