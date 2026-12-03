import numpy as np
from scipy.integrate import quad
from scipy.special import jv
exec(open('calculs/881_lentilles_cov_cgm/V/v_881.py').read().split('# --- modèles')[0].split('# --- données')[0])
# spectre EH (repris de V) -- recopie minimale
th=2.7255/2.7; wm=Om*h*h; wb=Ob*h*h; fb=Ob/Om
sMpc=44.5*np.log(9.83/wm)/np.sqrt(1+10*wb**0.75); aG=1-0.328*np.log(431*wm)*fb+0.38*np.log(22.3*wm)*fb*fb
def Tk(k):
    Ge=Om*h*(aG+(1-aG)/(1+(0.43*k*h*sMpc)**4)); q=k*th*th/Ge; L=np.log(2*np.e+1.8*q); C=14.2+731/(1+62.5*q); return L/(L+C*q*q)
kg=np.geomspace(1e-5,1e3,200001); P0=kg**ns*Tk(kg)**2; W=lambda x: 3*(np.sin(x)-x*np.cos(x))/x**3
P0*=0.811**2/np.trapezoid(P0*W(8*kg)**2*kg**3/(2*np.pi**2),np.log(kg))
Ez=lambda z: np.sqrt(Om*(1+z)**3+1-Om)
chi=lambda z: quad(lambda x: 2997.9/Ez(x),0,z)[0]   # Mpc/h
Dg=lambda a: Ez(1/a-1)*quad(lambda x: 1/(x*Ez(1/x-1))**3,1e-6,a)[0]; D0=Dg(1.0)
zs=0.7; cs=chi(zs); zz=np.linspace(0.005,zs-0.005,200); cc=np.array([chi(z) for z in zz]); DD=np.array([Dg(1/(1+z))/D0 for z in zz])
ell=np.geomspace(10,3e5,1200); Pk=[]
for l in ell:
    k=l/cc; integ=(cc*(cs-cc)/cs/cc*(1+zz))**2*np.interp(k,kg,P0)*DD**2*0  # placeholder
    g=(cs-cc)/cs*cc*(1+zz)
    integ=(g**2/cc**2)*np.interp(k,kg,P0)*DD**2
    Pk.append(2.25*(1/2997.9)**4*Om**2*np.trapezoid(integ,cc))
Pk=np.array(Pk)
# angles des rayons <=300 kpc a z_l=0.2 (D_A physique)
DA=chi(0.2)/h/(1.2)*1e3   # kpc
Rk=np.array([33.94,46.13,62.71,85.24,115.88,157.52,214.12,291.07]); thr=Rk/DA
r=1.359; 
def covLSS(t1,t2): return np.trapezoid(ell**2/(2*np.pi)*Pk*jv(2,ell*t1)*jv(2,ell*t2),np.log(ell))
CL=np.array([[covLSS(a,b) for b in thr] for a in thr])
# bruit de forme par lentille: sigma_e=0.27/composante, n_eff=6.2/arcmin^2, anneau dlnR=ln(1.359)
area=2*np.pi*(thr*180/np.pi*60)**2*np.log(r)
sn=0.27**2/(6.2*area)
print('theta (arcmin):',np.round(thr*180/np.pi*60,2))
print('LSS lineaire / bruit de forme (variance diag):',np.round(np.diag(CL)/sn,4))
print('avec facteur non lineaire x30 (majorant):',np.round(30*np.diag(CL)/sn,3))
