# Dossier 922 — estimateur pair sous C contre estimateur antérieur, sur des mélanges particules/antiparticules.
# Unités c = hbar = m = 1 ; Q_T = 1 ; repère de l'horloge = repère du laboratoire. Réseau 1D périodique, lissage de Helmholtz.
import numpy as np
rng=np.random.default_rng(922)
N=2**20; dx=20.0; L=N*dx; x=np.arange(N)*dx
k=2*np.pi*np.fft.fftfreq(N,dx); ell=4e4
def W(f): return np.real(np.fft.ifft(np.fft.fft(f)/(1+(k*ell)**2)))
def F(f,lf): return np.fft.ifft(np.fft.fft(f)/(1+(k*lf)**2))
def field(fm,sig,v0,nflow=400,homog=False):
    psi=np.zeros(N,complex); dt=np.zeros(N,complex); dxp=np.zeros(N,complex); v=[];wts=[]
    for i in range(nflow):
        p=0.0 if homog else np.round((v0+sig*rng.standard_normal())*L/(2*np.pi))*2*np.pi/L
        w=np.sqrt(1+p*p); a=np.exp(2j*np.pi*rng.random())
        if rng.random()>=fm: ph=np.exp(1j*p*x); psi+=a*ph; dt+=-1j*w*a*ph; dxp+=1j*p*a*ph
        else: ph=np.exp(-1j*p*x); psi+=a*ph; dt+=1j*w*a*ph; dxp+=-1j*p*a*ph
        v.append(p/w); wts.append(w*w)
    v=np.array(v);wts=np.array(wts)
    return psi,dt,dxp,np.average(v**2,weights=wts)-np.average(v,weights=wts)**2
def ancien(psi,dt,dxp):
    rho=W(abs(psi)**2); j=W(np.imag(np.conj(psi)*dxp)); jt=W(np.imag(np.conj(psi)*dt))
    return W(abs(dxp)**2)/rho-(j/rho)**2-(W(abs(dt)**2)-jt**2/rho)/rho
def pair(psi,dt,dxp,lf=0.0):
    if lf>0: psi,dt,dxp=F(psi,lf),F(dt,lf),F(dxp,lf)
    E=W(abs(dt)**2); pi=W(-np.real(np.conj(dt)*dxp)); S=W(abs(dxp)**2)
    return S/E-(pi/E)**2
sl=slice(N//4,3*N//4)
print("f-   sigma   v0   | vraie     | pair (médiane) | pair filtré 10 lC | ancien")
for fm,sig,v0 in [(0,1e-3,0),(0.1,1e-3,0),(0.1,3e-2,5e-2),(0.45,1e-3,1e-3),(0.45,3e-2,5e-2),(0.45,8e-4,0)]:
    psi,dt,dxp,tr=field(fm,sig,v0)
    print(f"{fm:4.2f} {sig:6.0e} {v0:5.0e} | {tr:.4e} | {np.median(pair(psi,dt,dxp)[sl]):.4e} | {np.median(pair(psi,dt,dxp,10.0)[sl]):.4e} | {np.median(ancien(psi,dt,dxp)[sl]):+.3e}")
for fm in [0.1,0.45]:
    psi,dt,dxp,_=field(fm,0,0,nflow=50,homog=True)
    print("mode homogène f-=",fm," pair max|.| =",np.max(abs(pair(psi,dt,dxp)[sl]))," ancien médiane =",np.median(ancien(psi,dt,dxp)[sl]))
