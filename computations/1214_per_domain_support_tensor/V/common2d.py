"""Shared spectral tools on a 2D periodic slice (flat), units 4 pi G = 1, a0 = 1, c = 1."""
import numpy as np

class Grid:
    def __init__(self, N, L):
        self.N, self.L = N, L
        self.dx = L / N
        x = (np.arange(N) - N//2) * self.dx
        self.X, self.Y = np.meshgrid(x, x, indexing="ij")
        k = 2*np.pi*np.fft.fftfreq(N, d=self.dx)
        k[N//2] = 0.0                       # drop Nyquist for odd derivatives (keeps d/dx anti-self-adjoint)
        self.kx, self.ky = np.meshgrid(k, k, indexing="ij")
        self.k2 = self.kx**2 + self.ky**2     # consistent with the first-derivative operator (Nyquist removed)
        self.dA = self.dx**2

    def d(self, f, axis):
        kk = self.kx if axis == 0 else self.ky
        return np.real(np.fft.ifft2(1j*kk*np.fft.fft2(f)))
    def grad(self, f):
        return np.array([self.d(f, 0), self.d(f, 1)])
    def div(self, V):
        return self.d(V[0], 0) + self.d(V[1], 1)
    def inv_lap(self, f):              # periodic solution of Lap u = f - <f>, zero mean
        F = np.fft.fft2(f)
        zero = self.k2 == 0
        k2 = np.where(zero, 1.0, self.k2)
        return np.real(np.fft.ifft2(np.where(zero, 0.0, -F/k2)))
    def helm(self, f, ell):            # (1 - ell^2 Lap)^{-1} f
        return np.real(np.fft.ifft2(np.fft.fft2(f)/(1 + ell**2*self.k2)))
    def pgauss(self, x0, y0, sx, sy, th=0.0):
        """Smooth PERIODIC bump (von Mises form), ~ exp(-(dx^2/sx^2 + dy^2/sy^2)/2) near its centre."""
        c, s = np.cos(th), np.sin(th)
        L = self.L
        # periodic coordinates: sin(2 pi d/L) L/(2 pi) ~ d near the centre
        dx = np.sin(np.pi*(self.X - x0)/L)*L/np.pi
        dy = np.sin(np.pi*(self.Y - y0)/L)*L/np.pi
        xr = c*dx + s*dy; yr = -s*dx + c*dy
        return np.exp(-0.5*(xr**2/sx**2 + yr**2/sy**2))
    def mean(self, f):
        return f.mean()
    def curl_of_scalar(self, psi):     # transverse field (d_y psi, -d_x psi)
        return np.array([self.d(psi, 1), -self.d(psi, 0)])

# constitutive functions, a0 = 1 (calU1 = 4 pi G U1)
def U1(p):
    s = np.sqrt(np.clip(1.0 - p, 0.0, None))
    return p**2*(4*(2+s)/(3*(1+s)**2) - 0.5)
def dU1(p):
    s = np.sqrt(np.clip(1.0 - p, 1e-300, None))
    return p + 2*p*(1/s - 1)
def d2U1(p):
    s = np.sqrt(1.0 - p)
    # calU1' = p + 2p(1/s - 1);  d/dp (2p/s) = 2/s + p/s^3
    return 1 + 2*(1/s - 1) + p/s**3
def psi_of_g(g):
    """Inverse of calU1': q such that calU1'(q) = g, via q = t(2-t), g = t(2-t)(1+t)/(1-t)."""
    g = np.asarray(g, dtype=float)
    lo = np.zeros_like(g); hi = np.ones_like(g)*(1 - 1e-16)
    for _ in range(64):
        mid = 0.5*(lo + hi)
        val = mid*(2-mid)*(1+mid)/(1-mid)
        big = val > g
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    t = 0.5*(lo + hi)
    q = t*(2-t)
    for _ in range(2):                  # Newton polish on calU1'(q) = g
        q = q - (dU1(q) - g)/d2U1(q)
        q = np.clip(q, 0.0, 1 - 1e-15)
    return q

# U_lambda(x) = lambda calU1(x/lambda) + (1-lambda) x^2/(2 lambda)
def Ulam(x, lam):
    q = x/lam
    return lam*U1(q) + (1-lam)*x**2/(2*lam)
def dUlam(x, lam):                    # d/dx
    q = x/lam
    return dU1(q) + (1-lam)*q
def dUlam_dlam(x, lam):               # d/dlambda at fixed x
    q = x/lam
    return U1(q) - q*dU1(q) - q**2/2
