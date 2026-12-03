"""932 E — analyse : couple par tranche de rayon initial (pente de ΔL entre 1 et 3 Gyr), fraction libre w(r) du condensat de GKR,
couple GKR, ralentissement de la barre et évolution de ℛ sur 5 Gyr."""
import numpy as np, os
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(here, os.environ.get('SORTIE', 'e932_sim.npz')))
out, bins, Om = d['out'], d['bins'], float(d['Om'])
t = out[:, 0]; sel = (t >= 1.0) & (t <= 3.0)
slopes = np.array([np.polyfit(t[sel], out[sel, j+1], 1)[0] for j in range(len(bins)-1)])  # M_sun kpc^2 / Gyr^2
# --- rapport rho_dispo / rho_ph (mêmes modèles que la simulation)
G = 4.4985e-6; a0 = 3.873e3; Mb, ab = 6e10, 3.0; M200, c = 1.2e12, 10.0
H = 0.0692; rhoc = 3*H**2/(8*np.pi*G); r200 = (3*M200/(4*np.pi*200*rhoc))**(1/3); rs = r200/c
mu = lambda x: np.log(1+x)-x/(1+x); Mnfw = lambda r: M200*mu(r/rs)/mu(c); Mbar = lambda r: Mb*r**2/(r+ab)**2; fb = Mb/M200
def Md(rf): return (1-fb)*Mnfw(brentq(lambda ri: ri*Mnfw(ri)-rf*(Mbar(rf)+(1-fb)*Mnfw(ri)), rf*1e-3, rf*50))
def rho(Mf, r, h=1e-4): return (Mf(r*(1+h))-Mf(r*(1-h)))/(2*h*r)/(4*np.pi*r**2)
gN = lambda r: G*Mbar(r)/r**2; nu = lambda y: 0.5+np.sqrt(0.25+1/y)
Mph = lambda r: (gN(r)*nu(gN(r)/a0)-gN(r))*r**2/G
Rb = 3.5
def ratio(r): return 0.84*rho(Md, r)/rho(Mph, r)
def w_free(R, A=0.2):
    ph = np.linspace(0, np.pi, 2001); return np.mean(R < 1+A*np.cos(2*ph))
centres = np.sqrt(np.maximum(bins[:-1], 0.25*Rb)*np.minimum(bins[1:], 200.0))
lines = []
Ttot = slopes.sum(); TG = 0.0
lines.append('tranche (R_b)   couple ΛCDM (fraction)   rho_dispo/rho_ph   w libre')
for j in range(len(slopes)):
    R = ratio(centres[j]); w = w_free(R); TG += w*slopes[j]
    lines.append(f'{bins[j]/Rb:5.1f}-{bins[j+1]/Rb:7.1f}   {slopes[j]/Ttot:+.3f}   {R:6.2f}   {w:.2f}')
# ralentissement : dL_b/dt = -T, L_b = I Om, barre de 1e10 M_sun (a = 3,5 ; b = 1,2 kpc) ; R_b fixe ; R_CR(Om) dans le potentiel total
I = 1e10*(3.5**2+1.2**2)/5
def vc(r):
    Mt = Md(r)+Mbar(r); return np.sqrt(G*Mt/r)
def Rcr(om): return brentq(lambda r: vc(r)/r-om, 0.5, 200)
def evol(T):
    om = Om; res = []
    for k in range(51):
        tt = 0.1*k
        res.append((tt, Rcr(om)/Rb))
        om -= T/I*0.1
        if om <= 0: break
    return res
eL, eG = evol(Ttot), evol(TG)
lines.append(f'couple total ΛCDM : {Ttot:.3e} M_sun kpc^2/Gyr^2 ; L_barre = {I*Om:.3e} ; temps de freinage L/T = {I*Om/Ttot:.2f} Gyr')
lines.append(f'couple GKR (condensat libre) : {TG:.3e} ; rapport T_GKR/T_ΛCDM = {TG/Ttot:.3f}')
for tt in [0, 1, 2, 3, 4, 5]:
    rl = [x[1] for x in eL if abs(x[0]-tt) < 1e-6]; rg_ = [x[1] for x in eG if abs(x[0]-tt) < 1e-6]
    lines.append(f't = {tt} Gyr : ℛ_ΛCDM = {rl[0] if rl else float("nan"):.2f}   ℛ_GKR = {rg_[0] if rg_ else float("nan"):.2f}')
open(os.path.join(here, os.environ.get('SORTIE', 'e932_sim.npz').replace('.npz', '_resultats.txt')), 'w').write('\n'.join(lines)+'\n')
print('\n'.join(lines))
