# Dossier 926 (M04) — rapport W|D Psi_f|^2 / W|Psi|^2 au centre de bosses de plus en plus étroites (exemple de l'audit),
# sans filtre et avec un filtre d'échelle l_f ; noyau de Helmholtz d'échelle 1 (1D).
import numpy as np
N=2**18; L=200.0; x=(np.arange(N)-N//2)*L/N; kk=2*np.pi*np.fft.fftfreq(N,L/N); Wk=1/(1+kk**2)
conv=lambda f,m: np.real(np.fft.ifft(np.fft.fft(f)*m))
for lf in [0.0,0.05]:
    res=[]
    for w in [0.1,0.01,0.002]:
        P=w**4*np.exp(-x**2/(2*w**2)); Pf=conv(P,1/(1+(kk*lf)**2)) if lf>0 else P
        dPf=conv(Pf,1j*kk); r=conv(dPf**2,Wk)[N//2]/conv(P**2,Wk)[N//2]; res.append(f"w={w}: {r:.4g}")
    print(f"l_f={lf}: "+", ".join(res))
