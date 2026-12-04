import sys; sys.path.insert(0,'computations/838_lensing_plateau/V')
from v838 import *
# analytic NFW (Wright & Brainerd) untruncated vs projection (truncation at 20 Mpc)
H = halo(10**10.69)
print("halo D1: logM200=%.4f c=%.3f R200=%.1f kpc"%(np.log10(H.M200),H.c,H.R200/3.0857e19))
def g_wb(x):
    x=np.asarray(x,float); out=np.empty_like(x)
    for i,xx in enumerate(x):
        if xx<1: a=np.arctanh(np.sqrt((1-xx)/(1+xx))); out[i]=(4*np.log(xx/2)/xx**2+8*a/(xx**2*np.sqrt(1-xx**2))-2/(xx**2-1)-4*a/((xx**2-1)*np.sqrt(1-xx**2)))
        else: a=np.arctan(np.sqrt((xx-1)/(1+xx))); out[i]=(4*np.log(xx/2)/xx**2+8*a/(xx**2*np.sqrt(xx**2-1))+2/(xx**2-1)*0-2/(xx**2-1)+4*a/((xx**2-1)**1.5))
    return out
R=np.array([0.05,0.2,1.0,3.0])*MPC
ds=DSigma(R, lambda r: H.M(r))
ana=H.rs*H.rhos*g_wb(R/H.rs)/SIG
print("NFW num/ana:", ds/ana)
print("point mass:", DSigma(R, lambda r: np.full(np.shape(r),1e11*MS))/(1e11*MS/(np.pi*R**2)/SIG))
iso=lambda r: 1e12*MS*np.asarray(r)/MPC
d=DSigma(R,iso); print("iso DS/(Sigma inf=M'/(4R)):", d/((1e12*MS/MPC)/(4*R)/SIG))
print("xi(8/h)=%.4f (z=.22) ; xi z0=%.4f"%(xi_lin(8/0.674), xi_lin(8/0.674)/D22**2), "D(0.22)=%.4f"%D22)
for r in [0.01,0.1,1,10,50,100]: print(r, xi_lin(r))
print("2h unit DS at 0.1,0.3,1,3 Mpc:", DS2h_unit(np.array([0.1,0.3,1,3])*MPC))
print("b_ST:", b_ST(H.M200))
