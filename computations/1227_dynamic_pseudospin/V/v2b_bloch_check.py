"""1227 / V - check of v2 case C: after full turns of the wall azimuth, does the wall come back (no secular drift)?"""
import numpy as np
from lib1227 import Chain, bloch_wall
K, ka, F, Gam, sB, I, dt = 1.0, 1.0, 0.05, 0.01, 1.0, 0.05, 0.004
x = np.arange(-20, 20 + 1e-9, 0.1)
dV = lambda n, F=F: np.stack([-Gam + 0 * n[0], 0 * n[1], -ka * n[2] - F / 2])
n = bloch_wall(x); v = np.zeros_like(n)
relax = Chain(x, sB, I, K, lambda n: dV(n, 0.0), alpha=5.0)
for _ in range(int(20 / dt)): n, v = relax.step(n, v, dt)
v[:] = 0
ch = Chain(x, sB, I, K, dV)
X0, p0 = ch.wall(n); P = [p0]; Xs = [0.0]; t = 0.0
for k in range(int(560 / dt)):
    n, v = ch.step(n, v, dt); t += dt
    if k % 100 == 0:
        X, p = ch.wall(n); Xs.append(X - X0); P.append(p)
P = np.unwrap(np.array(P)); Xs = np.array(Xs)
turns = abs(P - P[0]) / (2 * np.pi)
for m in (1, 2):
    i = np.argmin(abs(turns - m))
    print(f"after {m} turn(s) of psi (t ~ {i*100*dt:.0f}): X - X0 = {Xs[i]:+.4f}; X range so far [{Xs[:i+1].min():+.3f}, {Xs[:i+1].max():+.3f}]")
print(f"mean of X - X0 over the run: {Xs.mean():+.4f}  (half amplitude predicted Gamma*pi/F = {Gam*np.pi/F:.3f})")
