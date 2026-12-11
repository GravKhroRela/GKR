"""1145 E -- resonant torque with a finite frequency width (Gaussian of width w in omega),
to regularise turning points where d omega_eff/dr -> 0 (caustics of the delta rule)."""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1115/V")
from lib1115 import G, A0, Vp, Vpp, Phi2, dPhi2

def gauss(x, w): return np.exp(-0.5 * (x / w) ** 2) / (np.sqrt(2 * np.pi) * w)

def torque_smooth(r, q, rho, Sig, rho_mid, Om, K, rs, kap_eff, wid=3.0, nfine=4000):
    rf = np.linspace(r[0], r[-1], nfine)
    I = lambda a: np.interp(rf, r, a)
    qf, rhof, Sf, rmf, kf = I(q), I(rho), np.maximum(I(Sig), 0), I(rho_mid), I(kap_eff)
    cs2 = 4 * np.pi * G * rhof * kf; cL2 = 4 * np.pi * G * rmf * kf
    w = 2 * Om; dr = rf[1] - rf[0]
    wpar = np.sqrt(4*np.pi*G*rhof*Vpp(qf) + cs2*6/rf**2)
    wper = np.sqrt(4*np.pi*G*rhof*Vp(qf)/qf + cs2*6/rf**2)
    kk = 2 / rf
    spar = np.sqrt(2*np.pi*G*Sf*kk*Vpp(qf) + cL2*kk**2)
    sper = np.sqrt(2*np.pi*G*Sf*kk*Vp(qf)/qf + cL2*kk**2)
    F2par = 2*np.pi*16/15*rf**2*dPhi2(rf, K, rs)**2
    F2per = 2*np.pi*6.4*Phi2(rf, K, rs)**2
    Tr = np.pi/4*np.sum(rhof*(F2par*gauss(wpar-w, wid) + F2per*gauss(wper-w, wid)))*dr/Om
    Ts = np.pi/4*np.sum(Sf*2*np.pi*rf*(dPhi2(rf,K,rs)**2*gauss(spar-w,wid) + (2*Phi2(rf,K,rs)/rf)**2*gauss(sper-w,wid)))*dr/Om
    return Tr, Ts
