# 838 hors protocole : la contamination par satellites (+30 % au-dela de 0,3 Mpc selon MICE, Brouwer 2021) suffit-elle a reconcilier H1 avec KiDS entier ?
import io, contextlib, numpy as np
src = open('e_838.py').read().split('res = {}')[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
gb, y, C = lire_rar('Fig-4-5-C1_RAR-KiDS-isolated')
Mgal = 10 ** 10.69 * MS; Rs = np.sqrt(G * Mgal / gb); M200 = moster(Mgal / 1.3)
for b in (biaisST(M200), 0.0):
    P, _ = modeles(Mgal, Rs, b)
    for f in (1.0, 1.15, 1.3, 1.5, 2.0):
        boost = np.where(Rs > 0.3 * MPC, f, 1.0)
        c = {k: chi(y, C, p * boost, np.arange(len(gb))) for k, p in P.items()}
        print(f'KiDS entier, b={b:.2f}, facteur satellites {f:.2f} au-dela de 0,3 Mpc : ' + ' '.join(f'{k}={v:6.1f}' for k, v in c.items()))
print('rapport donnees / H1 (b ST) par classe :', np.round(y / modeles(Mgal, Rs, biaisST(M200))[0]['H1'], 2), '; R (kpc) :', np.round(Rs / KPC))
