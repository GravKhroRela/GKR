"""Dossier 1244 - verifier V. SI constants (same values as lib1243) and helpers for the
effective trio model of the author's note (hopping t, cell scale J_c, lattice pitch a)."""
import numpy as np
from scipy import integrate, special

HBAR = 1.054571817e-34
C = 2.99792458e8
G = 6.6743e-11
EV = 1.602176634e-19
KPC = 3.0857e19
MPC = 1e3 * KPC
PC = KPC / 1e3
KMS = 1e3
HBARC = HBAR * C

A0 = 1.132e-10
B = 6 * A0
EPS_L = B**2 / (4 * np.pi * G)
P_PL = C**4 / (8 * np.pi * G)
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
SIGS = 248e3
KU = 4.0e29
H0 = 67.4 * KMS / MPC


def rho_crit(H=H0):
    return 3 * H**2 / (8 * np.pi * G)


def Pi0(H=H0):
    return 0.5 * P_PL * LKH * 9 * H**2 / C**2


def ell(K=KU, H=H0):
    return np.sqrt(K / Pi0(H))


def V_inf(K=KU, sig=SIGS):
    return np.sqrt(2 * G * K / (np.pi * sig**2))


def f_birth(sig=SIGS):
    return 3 * LKH * C**2 / (2 * sig**2)


# ---------- note's effective numbers [note] ----------
K_COEF = 0.618448103      # K = K_COEF t^2/J_c   (p. 4)
TC_LATT = 0.160075        # inversion threshold on the cubic lattice (p. 5)
E_UNIF_TC = 0.190165      # uniform inversion cost at threshold, units J_c (p. 5)
EX0, EX2 = 0.618448103, 0.972145697   # K_ij/(N tau) = EX0 + EX2 x^2 (p. 8)
GRAD = 0.771846           # background gradient energy -GRAD tau |DPhi|^2/(4 a c^4) (p. 8)
U_MIX = 31 / 15           # E_sep - E_ens at zero hopping, mixed exchanges off (p. 17)
TC_MIX, TC_CEN = 0.25408269, 0.18592636   # binding thresholds (p. 17)
TABLE_P18 = [(0.10, 0.98010, 0.254, 0.00639), (0.20, 0.18293, 0.959, 0.333),
             (0.24, 0.01620, 3.726, 53.72), (0.25, 0.00148, 12.847, 6958.0)]


# ---------- two-body lattice model (toy reconstruction, Koster-Slater) ----------
# A and B hop with amplitude t on the simple cubic lattice; on-site attraction -U.
# At zero total momentum the relative coordinate hops with 2t: E_rel(k) = -4t sum cos k_i,
# band bottom -12t. Energies in units of J_c.
def _ie(n, z):
    return special.ive(n, z)


def lg_integ(kind, d, t):
    """Laplace integrals of the lattice Green's function, d = binding (>0), t = hopping.
    kind 'G': int e^{-ds} I0e^3 ; 'N': int s e^{-ds} I0e^3 ;
    'R': int 16 t^2 s^3/6 e^{-ds} (I0e-I2e)/2 I0e^2  (x-component of sum r^2 |psi|^2).
    Numerical part up to S with 4tS = 1e6, analytic asymptotic tail beyond."""
    S = 1e6 / (4 * t)
    if kind == 'G':
        f = lambda s: np.exp(-d * s) * _ie(0, 4 * t * s)**3
        p, cst = -1.5, (8 * np.pi * t)**-1.5
    elif kind == 'N':
        f = lambda s: s * np.exp(-d * s) * _ie(0, 4 * t * s)**3
        p, cst = -0.5, (8 * np.pi * t)**-1.5
    else:
        f = lambda s: 16 * t**2 * s**3 / 6 * np.exp(-d * s) * 0.5 * (_ie(0, 4 * t * s) - _ie(2, 4 * t * s)) * _ie(0, 4 * t * s)**2
        p, cst = 0.5, (2 * t / 3) * (8 * np.pi * t)**-1.5
    edges = np.concatenate(([0.0], np.logspace(np.log10(0.01 / t), np.log10(S), 60)))
    if d > 0:
        edges = edges[edges <= max(60.0 / d, 0.02 / t)]
        if edges[-1] < S and 60.0 / d < S:
            edges = np.append(edges, 60.0 / d)
    tot = 0.0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        v, _ = integrate.quad(f, a_, b_, limit=200, epsabs=0, epsrel=1e-12)
        tot += v
    Send = edges[-1]
    # tail: cst * int_Send^inf s^p e^{-ds} ds
    if d * Send < 50:
        if d > 0:
            tail = cst * d**(-p - 1) * special.gammaincc(p + 1, d * Send) * special.gamma(p + 1) if p + 1 > 0 else \
                cst * upper_neg_half(d, Send)
        else:
            tail = cst * Send**(p + 1) / (-(p + 1)) if p < -1 else np.inf
        tot += tail
    return tot


def upper_neg_half(d, S):
    # int_S^inf s^{-3/2} e^{-ds} ds = 2 e^{-dS}/sqrt(S) - 2 sqrt(pi d) erfc(sqrt(dS))
    return 2 * np.exp(-d * S) / np.sqrt(S) - 2 * np.sqrt(np.pi * d) * special.erfc(np.sqrt(d * S))


W_WATSON = 0.505462019717326


def G0(E, t):
    return lg_integ('G', -12 * t - E, t)


def bound_energy(t, U):
    """binding b = -12t - E > 0 solving 1 = U G0(E) (units J_c); None if unbound."""
    from scipy.optimize import brentq
    if t > 0 and U * W_WATSON / (4 * t) <= 1:
        return None
    g = lambda lb: U * lg_integ('G', np.exp(lb), t) - 1
    return np.exp(brentq(g, np.log(1e-12), np.log(U + 20), xtol=1e-13))


def pair_moments(t, U, b):
    return lg_integ('N', b, t), 3 * lg_integ('R', b, t)


def pair_size_psep(t, U):
    b = bound_energy(t, U)
    if b is None:
        return None
    norm, r2 = pair_moments(t, U, b)
    p_on = (1.0 / U**2) / norm
    return b, np.sqrt(r2 / norm), 1 - p_on
