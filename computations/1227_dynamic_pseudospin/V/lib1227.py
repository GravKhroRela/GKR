"""1227 / V : minimal pseudo-spin field n(x,t) on S^2 in 1D, with Berry term s_B, inertia I (= K_u/(pi^2 c^2) in GKR units),
stiffness K, selection potential V(n) and optional Gilbert-like damping alpha.  lambda = (1 - n_z)/2 (north pole = blocked).
Equation (unit-vector form of L = s_B (1-cos th) phi_dot + I/2 |n_dot|^2 - K/2 |n'|^2 - V):
    I n_dd = s_B n x n_d + h_perp - I |n_d|^2 n - alpha s_B n_d ,   h = K n'' - dV/dn
"""
import numpy as np


def cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


class Chain:
    def __init__(self, x, sB, I, K, dVdn, alpha=0.0, left=(0, 0, -1), right=(0, 0, 1)):
        self.x, self.dx = x, x[1] - x[0]
        self.sB, self.I, self.K, self.dVdn, self.alpha = sB, I, K, dVdn, alpha
        self.left, self.right = np.array(left, float), np.array(right, float)

    def lap(self, n):
        p = np.concatenate([self.left[:, None], n, self.right[:, None]], axis=1)
        return (p[:, 2:] - 2 * p[:, 1:-1] + p[:, :-2]) / self.dx**2

    def acc(self, n, v):
        h = self.K * self.lap(n) - self.dVdn(n)
        hp = h - np.sum(n * h, 0) * n
        a = (self.sB * cross(n, v) + hp - self.alpha * self.sB * v) / self.I - np.sum(v * v, 0) * n
        return a

    def step(self, n, v, dt):
        def f(n, v): return v, self.acc(n, v)
        k1 = f(n, v); k2 = f(n + dt / 2 * k1[0], v + dt / 2 * k1[1])
        k3 = f(n + dt / 2 * k2[0], v + dt / 2 * k2[1]); k4 = f(n + dt * k3[0], v + dt * k3[1])
        n2 = n + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v2 = v + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        n2 /= np.linalg.norm(n2, axis=0)
        v2 -= np.sum(n2 * v2, 0) * n2
        return n2, v2

    def wall(self, n):
        lam = (1 - n[2]) / 2
        X = self.x[0] + np.sum(lam) * self.dx
        i = np.argmin(np.abs(n[2]))
        psi = np.arctan2(n[1, i], n[0, i])
        return X, psi


def bloch_wall(x, X0=0.0, w=1.0, psi=0.0):
    th = 2 * np.arctan(np.exp(-(x - X0) / w))       # th = pi (lam = 1) on the left, 0 on the right
    return np.stack([np.sin(th) * np.cos(psi), np.sin(th) * np.sin(psi), np.cos(th)])
