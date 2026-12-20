"""V1258 - Q2/Q3/Q4: dipole with an orientable axis. Check limits, then thresholds on the locking gam."""
from lib1258 import *
r = X * U.Lkpc
print(f'profile D: L = {U.Lkpc:.3f} kpc, B = {U.B:.2f}, x_c = {Pr.xc:.4f} ({Pr.xc*U.Lkpc:.1f} kpc)')
i50 = np.argmax(lam < 0.5)
for rk in (100, 172.5, 250, 300, 391, 450, 550, 700, 900):
    i = np.argmin(abs(r - rk))
    print(f'  r={rk:6.1f} kpc lam={lam[i]:.4f} u={u[i]:.4f} u\'={up[i]:.4f} (1/L) w={w[i]:.3e}  u\'^2/w^2={up[i]**2/max(w[i],1e-30)**2:.3e}')
# limits
print('rigid axis (1255): min H1(kp=0)=%+.5f, kp=0.286 -> %+.5f, kp=1 -> %+.5f' % (mineig(block(0, None, 0)), mineig(block(0.286, None, 0)), mineig(block(1.0, None, 0))))
print('free axis (gam=0, kn=0), kp=1: min H1 = %+.5f (should return to the 1255 value -0.21485)' % mineig(block(1.0, 0.0, 0.0, reg=1e-12)))
print('very strong locking gam=1e12, kp=1: %+.5f' % mineig(block(1.0, 1e12, 0.0)))
