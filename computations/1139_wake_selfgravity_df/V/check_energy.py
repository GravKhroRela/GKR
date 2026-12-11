"""F = 0 energy conservation of the KDK integrator in the static host (dt = 1e-4 and 2e-4)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from model import Host, G, TU
h = Host()
for dt in (1e-4, 2e-4):
    R0 = np.array([80., 140., 200., 30., 10.]); vt = np.array([0.5, 0.5, 0.5, 0.1, 0.05])
    x = np.zeros((5, 3)); x[:, 0] = R0
    v = np.zeros((5, 3)); v[:, 1] = vt * h.vc(R0)
    E0 = h.phi(R0) + 0.5 * (v ** 2).sum(1)
    acc = lambda x: -G * h.Mtot(np.linalg.norm(x, axis=1))[:, None] / np.linalg.norm(x, axis=1)[:, None] ** 3 * x
    a = acc(x); rmin = R0.copy()
    for i in range(int(6 / TU / dt)):
        v += 0.5 * dt * a; x += dt * v; a = acc(x); v += 0.5 * dt * a
        rmin = np.minimum(rmin, np.linalg.norm(x, axis=1))
    R = np.linalg.norm(x, axis=1)
    E = h.phi(R) + 0.5 * (v ** 2).sum(1)
    print('dt', dt, 'rel dE', np.round((E - E0) / abs(E0), 7), 'rperi', np.round(rmin, 2))
