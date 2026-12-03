"""931 V — contrôle indépendant (ne lit pas E) : croissance sous-horizon quasi statique de la matière noire couplée au khronon.
Limite c_chi k >> H, terme de masse nul : chi ≈ delta_dm'/k^2, d'où delta_dm'' + H delta_dm' = 4 pi G a^2 [rho_dm g_Y delta_dm + rho_b delta_b],
g_Y = (1-Y)/(1-2Y) ; les baryons suivent la gravité seule après la recombinaison (avant : couplés aux photons, sans croissance).
Fond ΛCDM Planck 2018. Sortie : correction relative de P(k) sous-horizon à z = 0 et à z = 0,5, et de f sigma8 à z = 0,5."""
import numpy as np
from scipy.integrate import solve_ivp
h = 0.6732117; wb, wc = 0.0223828, 0.1201075
Om_b, Om_c = wb/h**2, wc/h**2
Om_r = 4.18e-5/h**2*1.0  # photons + neutrinos sans masse (approx.)
Om_nu = 0.06/93.14/h**2
Om_L = 1-Om_b-Om_c-Om_r-Om_nu
a_rec = 1/1090.
def E2(a): return (Om_b+Om_c+Om_nu)/a**3+Om_r/a**4+Om_L
def dlnE_dlna(a): return 0.5*(-3*(Om_b+Om_c+Om_nu)/a**3-4*Om_r/a**4)/E2(a)
def rhs(lna, y, gY):
    a = np.exp(lna); dc, dcp, db, dbp = y  # dérivées en ln a
    src = 1.5/E2(a)/a**3
    fric = 2+dlnE_dlna(a)
    ddc = -fric*dcp + src*(Om_c*gY*dc + Om_b*db*(a > a_rec))
    ddb = (-fric*dbp + src*(Om_c*dc + Om_b*db)) if a > a_rec else 0.0
    return [dcp, ddc, dbp if a > a_rec else 0.0, ddb]
def grow(Y, a_ini=1e-5):
    gY = (1-Y)/(1-2*Y)
    y0 = [1.0, 1.0/np.log(1e2), 0.0, 0.0]  # mode croissant logarithmique en ère radiative (normalisation arbitraire, commune)
    sol = solve_ivp(rhs, (np.log(a_ini), 0), y0, args=(gY,), rtol=1e-10, atol=1e-12, dense_output=True, method='LSODA')
    out = {}
    for z in [0.0, 0.5]:
        a = 1/(1+z); dc, dcp, db, dbp = sol.sol(np.log(a))
        dm = (Om_c*dc+Om_b*db)/(Om_c+Om_b); dmp = (Om_c*dcp+Om_b*dbp)/(Om_c+Om_b)
        out[z] = (dm, dmp)
    return out
r0 = grow(0.0)
for Y in [1e-3, 1e-2, 1e-1]:
    r = grow(Y)
    dP0 = (r[0.0][0]/r0[0.0][0])**2-1
    dP5 = (r[0.5][0]/r0[0.5][0])**2-1
    dfs8 = r[0.5][1]/r0[0.5][1]-1      # f sigma8 ∝ d delta/d ln a
    print(f'Y={Y:g}  dP/P(z=0)={dP0:.4e}  dP/P(z=0.5)={dP5:.4e}  d(f sigma8)/(f sigma8)(z=0.5)={dfs8:.4e}  ;  /Y : {dP0/Y:.3f}')
