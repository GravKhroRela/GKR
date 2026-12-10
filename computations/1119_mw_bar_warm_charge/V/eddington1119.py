"""1119 V -- robust Eddington inversion (ergodic DF) for a spherical density in a given spherical
potential.  f(E) = (sqrt8 pi^2)^-1 [ int_0^E rho''(Psi) dPsi / sqrt(E-Psi) + rho'(0)/sqrt(E) ],
rho'' piecewise constant on segments, kernel integrated exactly."""
import numpy as np

def psi_of(r, g, tail=None):
    """Psi(r) = int_r^inf g dr; tail = value at r[-1] (default: g[-1] r[-1] for a ~flat curve is NOT finite;
    use Kepler tail G M/r -> g r)."""
    seg = 0.5 * (g[1:] + g[:-1]) * np.diff(r)
    Psi = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    return Psi + (g[-1] * r[-1] if tail is None else tail)

def eddington(r, rho, Psi, nE=500):
    # order by increasing Psi (decreasing r); drop flat parts
    P = Psi[::-1]; R = rho[::-1]; rr = r[::-1]
    d1 = np.diff(R) / np.diff(P)                    # rho' on segments
    Pm = 0.5 * (P[1:] + P[:-1])
    d2 = np.diff(d1) / np.diff(Pm)                   # rho'' on inner nodes' segments [Pm_i, Pm_{i+1}]
    a = Pm[:-1]; b = Pm[1:]
    E = np.geomspace(P[2], P[-1] * 0.995, nE)
    f = np.empty(nE)
    for i, e in enumerate(E):
        lo = a; hi = np.minimum(b, e)
        m = lo < e
        k = 2 * (np.sqrt(e - lo[m]) - np.sqrt(np.maximum(e - hi[m], 0)))
        # first segment [P0, Pm0] with slope d1[0]
        f[i] = np.sum(d2[m] * k) + d1[0] / np.sqrt(e - P[0])
    f /= np.sqrt(8) * np.pi ** 2
    rE = np.interp(E, P, rr)
    return E, f, rE
