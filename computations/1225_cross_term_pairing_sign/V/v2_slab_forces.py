"""Dossier 1225 - verifier V. Q1/Q3: forces on each population from the action's static energy (1D periodic slab).

Units 4 pi G = 1, a0 = 1. Populations: baryons b (no label), host charge k (label k, activity lam(x)),
dust d (another label, lam_d = 0). Gauss: dq/dx = -(rho - mean), q = -dPhi/dx.
Static energy:  E = int [ -(q_b + q_k + q_d)^2/2 + W(lam, q_k) ] dx,  W = lam U1(|q_k|) + lam(1-lam) q_k^2/2
(= U_lam(lam |q_k|), rotors read the host label only).
Chemical potentials: mu_b = mu_d = Phi_tot ; mu_k = Phi_tot + inv_d(W_q).  Force per unit mass: -mu'.
Checks: (a) finite-difference functional derivatives vs analytic ; (b) dust feels the host charge with
coefficient 1 ; (c) action-reaction between populations ; (d) total force = - int dW/dlam lam' dx
(goes to the state field), zero for uniform lam ; (e) linear self-force coefficient of the host (1-lam)^2.
"""
import numpy as np

N, L = 1024, 1.0
x = np.arange(N) * L / N
dx = L / N
k = 2 * np.pi * np.fft.fftfreq(N, d=dx)


def U1(p):
    p = np.abs(p); s = np.sqrt(1 - p); return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
def dU1(p, h=1e-7):
    return (U1(np.abs(p) + h) - U1(np.abs(p) - h)) / (2 * h) * np.sign(p)


def inv_d(f):                      # zero-mean antiderivative
    fh = np.fft.fft(f); fh[0] = 0; out = np.zeros_like(fh); out[1:] = fh[1:] / (1j * k[1:])
    return np.real(np.fft.ifft(out))
def ddx(f): return np.real(np.fft.ifft(1j * k * np.fft.fft(f)))


def field(rho): return -inv_d(rho - rho.mean())          # q
def potential(rho): return -inv_d(field(rho))            # Phi with q = -Phi'


def blob(c, w, A): return A * np.exp(-0.5 * ((x - c + 0.5) % 1 - 0.5)**2 / w**2)


def W(lam, q): return lam * U1(q) + lam * (1 - lam) * q**2 / 2
def Wq(lam, q): return lam * dU1(q) + lam * (1 - lam) * q
def Wl(lam, q): return U1(q) + (1 - 2 * lam) * q**2 / 2


def energy(rb, rk, rd, lam):
    qb, qk, qd = field(rb), field(rk), field(rd)
    return np.sum(-(qb + qk + qd)**2 / 2 + W(lam, qk)) * dx


def mus(rb, rk, rd, lam):
    phi = potential(rb + rk + rd)
    qk = field(rk)
    return phi, phi, phi + inv_d(Wq(lam, qk))          # mu_b, mu_d, mu_k


out = []
P = out.append
rb = blob(0.45, 0.03, 2.0)
rk = blob(0.40, 0.06, 2.5)
rd = blob(0.62, 0.03, 1.5)
for label, lam in (("lam profile (wall)", 0.5 * (1 + np.tanh((0.25 - np.abs(((x - 0.42 + 0.5) % 1) - 0.5)) / 0.04)) * 0.999),
                   ("uniform lam = 0.6", np.full(N, 0.6)),
                   ("uniform lam = 1", np.full(N, 1.0))):
    qk = field(rk)
    P(f"== {label}: max|q_k| = {np.abs(qk).max():.3f}, max|q_tot| = {np.abs(field(rb+rk+rd)).max():.3f}")
    mb, md, mk = mus(rb, rk, rd, lam)
    # (a) finite-difference functional derivative, mass-conserving pair perturbation
    i, j, eps = 400, 700, 1e-6
    for name, r_idx, mu in (("dust", 2, md), ("host", 1, mk), ("baryons", 0, mb)):
        rr = [rb.copy(), rk.copy(), rd.copy()]
        rr[r_idx][i] += eps / dx; rr[r_idx][j] -= eps / dx
        Ep = energy(*rr, lam)
        rr[r_idx][i] -= 2 * eps / dx; rr[r_idx][j] += 2 * eps / dx
        Em = energy(*rr, lam)
        fd = (Ep - Em) / (2 * eps)
        P(f"   (a) {name:8s}: dE/dm (FD) = {fd:+.8f} ; mu_i - mu_j (analytic) = {mu[i]-mu[j]:+.8f}")
    # (b) dust potential includes host charge with coefficient 1
    phi_nohost = potential(rb + rd)
    c = np.dot(md - phi_nohost, potential(rk)) / np.dot(potential(rk), potential(rk))
    P(f"   (b) mu_dust = Phi(b+d) + c * Phi(host), c = {c:.10f}")
    # forces (per volume), positive along +x
    fb, fd_, fk = -rb * ddx(mb), -rd * ddx(md), -rk * ddx(mk)
    Fb, Fd, Fk = fb.sum() * dx, fd_.sum() * dx, fk.sum() * dx
    # (c) action-reaction, pair by pair (gravitational pairs)
    qb, qd = field(rb), field(rd)
    F_d_on_k, F_k_on_d = np.sum(rk * qd) * dx, np.sum(rd * qk) * dx
    F_b_on_k, F_k_on_b = np.sum(rk * qb) * dx, np.sum(rb * qk) * dx
    F_k_on_k_grav = np.sum(rk * qk) * dx
    F_supp = -np.sum(rk * Wq(lam, qk)) * dx
    P(f"   (c) host<-dust {F_d_on_k:+.6e}, dust<-host {F_k_on_d:+.6e}, sum {F_d_on_k+F_k_on_d:+.1e}")
    P(f"       host<-bar  {F_b_on_k:+.6e}, bar<-host  {F_k_on_b:+.6e}, sum {F_b_on_k+F_k_on_b:+.1e}")
    P(f"       host self-gravity {F_k_on_k_grav:+.1e} ; support force on host {F_supp:+.6e}")
    # (d) total force on matter = - int dW/dlam * lam' dx
    Ftot = Fb + Fd + Fk
    Fu = -np.sum(Wl(lam, qk) * ddx(lam)) * dx
    P(f"   (d) total force on matter {Ftot:+.6e} ; -int W_lam lam' dx = {Fu:+.6e}")
    # translation check: shift all matter by +s, lam fixed
    s = 1e-4
    sh = lambda f, s: np.real(np.fft.ifft(np.fft.fft(f) * np.exp(-1j * k * s)))
    dEds = (energy(sh(rb, s), sh(rk, s), sh(rd, s), lam) - energy(sh(rb, -s), sh(rk, -s), sh(rd, -s), lam)) / (2 * s)
    P(f"       translation: -dE/ds = {-dEds:+.6e}")
    # (e) linear self-force coefficient (small field)
    lam0 = float(np.median(lam))
P("(e) linear self-force per unit mass on the host label: q - W_q -> (1-lam)^2 q at small q")
for lam0 in (0.2, 0.5, 0.8, 1.0):
    q = 1e-5
    P(f"    lam={lam0}: (q - W_q)/q = {(q - Wq(lam0, q))/q:.6f} ; (1-lam)^2 = {(1-lam0)**2:.6f}")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
