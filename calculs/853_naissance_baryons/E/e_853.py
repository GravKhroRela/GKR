# Dossier 853 -- E. Ressort de poids w(lambda) = 1 - lambda^2 : pas de naissance par le ressort seul, preference de volume conservee.
import io, contextlib, numpy as np
exec(open('calculs/850d_selection/E/e_850d.py').read().split("print(f'W0p =")[0])
lam = lambda u: u * u * (3 - 2 * u)
def U_w(u, M200, r, f=0.0):
    dU, c0, rs2, spring, G0, y = bilan(M200, r, f, 'F2'); l = lam(u)
    gain = Apol * (G2L(l * y) / l if l > 1e-12 else 0.0)
    return 16 * W0p * u * u * (1 - u) ** 2 + gain + (2 - f) * rs2 * l * l + spring * (1 - l * l) + W0p * l
us = np.linspace(0, 1, 801)
print('w = 1 - lambda^2 : courbure en u = 0 (naissance) et minimum global')
for l in (10, 11, 12, 13):
    M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2); row = []
    for x in (0.03, 0.1, 0.3, 0.6):
        r = x * Rs; U = np.array([U_w(u, M2, r) for u in us]); i = int(np.argmin(U))
        d2 = (U[2] - 2 * U[1] + U[0]) / (us[1] - us[0]) ** 2
        # barriere depuis u = 0 vers le minimum
        barr = U[:i + 1].max() - U[0] if i > 0 else 0.0
        row.append(f'{x}: u_min={us[i]:.2f} U\'\'(0)={d2:+.1e} barriere={barr:.1e}')
    print(f'  1e{l} : ' + ' | '.join(row))
