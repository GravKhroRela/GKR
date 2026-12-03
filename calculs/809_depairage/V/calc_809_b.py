# 809b-V : Q(r) au coeur des amas et des groupes. Derivation independante (conventions 809-V etape 1, e1_809.py).
import numpy as np, glob, os
from scipy.optimize import brentq
from scipy.integrate import quad
SP='donnees/sparc/'
D7='donnees/donnees_astro/contenu/07_amas_groupes_xcop/'
OUT=os.path.dirname(os.path.abspath(__file__))
G=6.67430e-11; Msun=1.98892e30; kpc=3.085677581e19; Mpc=1e3*kpc; km=1e3
h=0.674; H0=67.4e3/Mpc; fc=0.84; rhoc=3*H0**2/(8*np.pi*G)
U_rho=Msun/kpc**3; U_Q=U_rho/km**3
lg=np.log10
def mfun(x): return np.log1p(x)-x/(1+x)
def moster(M): x=M/10**11.590; return 2*0.0351/(x**-1.376+x**0.608)
def M200_of(Ms): return 10**brentq(lambda lm: np.log10(moster(10**lm)*10**lm)-np.log10(Ms),6,17,xtol=1e-12)
def cDM(M200): return 10**(0.905-0.101*np.log10(M200*h/1e12))
def R200_of(M200): return (3*M200*Msun/(4*np.pi*200*rhoc))**(1/3)   # m
xm=brentq(lambda x: x*x/(1+x)**2-mfun(x),0.5,10)

class NFW:
    """M200 [Msun], c, R200 [m]. Rayons en kpc dans les methodes publiques."""
    def __init__(s,M200,c,R200):
        s.M200=M200; s.c=c; s.R200=R200; s.rs=R200/c
        s.rho0=M200*Msun/(4*np.pi*s.rs**3*mfun(c))
        s.V200sq=G*M200*Msun/R200
    def M(s,r): x=r*kpc/s.rs; return s.M200*Msun*mfun(x)/mfun(s.c)            # kg
    def rhobar(s,r): return s.M(r)/(4*np.pi/3*(r*kpc)**3)/U_rho                 # Msun/kpc3
    def rho(s,r): x=r*kpc/s.rs; return s.rho0/(x*(1+x)**2)/U_rho
    def vmax(s): return np.sqrt(G*s.M200*Msun*mfun(xm)/mfun(s.c)/(xm*s.rs))     # m/s
    def sigJ(s,r):
        """dispersion 1D de Jeans isotrope, halo NFW non tronque (m/s)"""
        x=np.atleast_1d(r*kpc/s.rs).astype(float); out=np.empty_like(x)
        f=lambda y: mfun(y)/(y**3*(1+y)**2)
        for i,xi in enumerate(x):
            I=quad(f,xi,np.inf,limit=400,epsabs=0,epsrel=1e-10)[0]
            out[i]=np.sqrt(s.V200sq*s.c/mfun(s.c)*xi*(1+xi)**2*I)
        return out if np.ndim(r) else out[0]

def r_s(Qfun,rmin,rmax,Qs,n=2000):
    """plus grand r de [rmin,rmax] ou Q(r)>=Qs ; 0 si nulle part"""
    r=np.geomspace(rmin,rmax,n); q=Qfun(r); ok=q>=Qs
    if not ok.any(): return 0.0
    i=np.where(ok)[0][-1]
    if i==n-1: return rmax
    return brentq(lambda t: lg(Qfun(np.array([t]))[0])-lg(Qs),r[i],r[i+1],xtol=1e-10)

# ---------------- galaxies SPARC ----------------
mrt={}
for l in open(SP+'SPARC_Lelli2016c.mrt'):
    f=l.split()
    if len(f)==19 and f[1].isdigit(): mrt[f[0]]=float(f[7])*1e9
GAL=[]
for fn in sorted(glob.glob(SP+'rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.atleast_2d(np.loadtxt(fn,comments='#',usecols=range(6)))
    Rl=d[-1,0]; M200=M200_of(0.5*mrt[name]); c=cDM(M200); H=NFW(M200,c,R200_of(M200))
    sig=H.vmax()/np.sqrt(2)
    g=dict(name=name,Rl=Rl,H=H,sig=sig/km,R200=H.R200/kpc)
    g['Q0']=fc*H.rhobar(Rl)/(sig/km)**3                    # principal
    g['Q2']=fc*H.rho(Rl)/(sig/km)**3                       # variante 2 : densite locale
    g['sJ']=H.sigJ(Rl)/km
    g['Q3']=fc*H.rhobar(Rl)/g['sJ']**3                     # variante 3 : sigma Jeans(R_last)
    GAL.append(g)
def gmin(k):
    i=int(np.argmin([g[k] for g in GAL])); return GAL[i][k],GAL[i]['name']
Qs0,nQs0=gmin('Q0'); Qs2,nQs2=gmin('Q2'); Qs3,nQs3=gmin('Q3')
Qbas=Qs0*10**-0.02

# ---------------- amas X-COP ----------------
CL=[]
L=[l for l in open(D7+'xcop_eckert19.csv') if not l.startswith('#')]; hd=L[0].strip().split(',')
for l in L[1:]:
    v=dict(zip(hd,l.strip().split(',')))
    M200=float(v['MHSE200'])*1e14; c=float(v['c200']); R200=float(v['R200_Mpc'])*Mpc
    H=NFW(M200,c,R200); fb=float(v['fgas200'])+0.010
    sig=np.sqrt(G*M200*Msun/(2*R200))/km
    R500=float(v['R500_Mpc'])*1e3
    # controle de coherence interne (information) : M_NFW(<R500) vs MHSE500, R200 implique par rho_c(z)
    z=float(v['z']); Ez2=0.315*(1+z)**3+0.685
    R200z=(3*M200*Msun/(4*np.pi*200*rhoc*Ez2))**(1/3)/Mpc
    CL.append(dict(name=v['name'],H=H,fb=fb,sig=sig,rmax=R500,M500ratio=H.M(R500)/Msun/(float(v['MHSE500'])*1e14),R200z=R200z,R200f=R200/Mpc))

# ---------------- groupes (9, Ursa Major exclu) ----------------
GR=[]
L=open(D7+'auteur_milgrom10_groups.csv').read().strip().split('\n'); hd=L[0].split(',')
for l in L[1:]:
    v=dict(zip(hd,l.split(',')))
    sig=float(v['sigma_obs_kms']); Rp=float(v['R_proj_kpc'])
    if not float(v['sigma_MOND_kms'])<sig: excl=v['name']; continue
    Ms=10**float(v['log10_Mstar']); Md=10**float(v['log10_Mdyn']); fg=float(v['f_gas'])
    Mb=Ms/(1-fg)                                    # lecture A
    # (1-f_b) M_NFW(<Rp) = Mdyn - Mb avec f_b = Mb/M_NFW(<Rp)  <=>  M_NFW(<Rp) = Mdyn
    def eq(lm):
        M=10**lm; H=NFW(M,cDM(M),R200_of(M)); return lg(H.M(Rp)/Msun)-lg(Md)
    M200=10**brentq(eq,10,17,xtol=1e-12); H=NFW(M200,cDM(M200),R200_of(M200))
    fb=Mb/(H.M(Rp)/Msun)
    GR.append(dict(name=v['name'],alias=v['alias'],H=H,fb=fb,sig=sig,rmax=Rp,Mb=Mb,Md=Md,M200=M200,c=H.c,R200=H.R200/kpc))

# ---------------- fonctions Q(r) ----------------
def Qf(o,var):
    H=o['H']; fcl=1-o['fb']
    if var in ('0','bas'): return lambda r: fcl*H.rhobar(r)/o['sig']**3
    if var=='2': return lambda r: fcl*H.rho(r)/o['sig']**3
    if var=='3': return lambda r: fcl*H.rhobar(r)/(H.sigJ(r)/km)**3
QS={'0':Qs0,'bas':Qbas,'2':Qs2,'3':Qs3}
RES={}
for var in ('0','bas','2','3'):
    n=600 if var=='3' else 2000
    for o in CL+GR:
        o['rs_'+var]=r_s(Qf(o,var),5.0,o['rmax'],QS[var],n=n)
    rcl=[o['rs_'+var] for o in CL]; rgr=[o['rs_'+var] for o in GR]
    a_ok=max(rcl)<=10; g_all=max(rgr)<=10; Ng30=sum(r>30 for r in rgr)
    verd='PASSE' if (a_ok and g_all) else ('PARTIEL' if (a_ok and Ng30<=2) else 'ECHOUE')
    RES[var]=dict(rsmax_cl=max(rcl),rsmax_gr=max(rgr),Ng30=Ng30,verd=verd)

# Q aux bornes (diagnostic)
for o in CL+GR:
    o['Q5']=Qf(o,'0')(np.array([5.0]))[0]; o['Qmax']=Qf(o,'0')(np.array([o['rmax']]))[0]
    o['Q5_2']=Qf(o,'2')(np.array([5.0]))[0]; o['Q5_3']=Qf(o,'3')(np.array([5.0]))[0]

# ---------------- variante 4 : r_s,gal ----------------
for g in GAL:
    H=g['H']; f=lambda r: lg(fc*H.rhobar(r)/g['sig']**3)-lg(Qs0)
    hi=g['Rl']
    while f(hi)>0: hi*=2
    g['rsg']=g['Rl'] if f(g['Rl'])<=0 else brentq(f,g['Rl'],hi,xtol=1e-10)
rsg=np.array([g['rsg'] for g in GAL]); rl=np.array([g['Rl'] for g in GAL]); r2=np.array([g['R200'] for g in GAL])

# ---------------- sortie ----------------
o_=open(os.path.join(OUT,'resultats_V_809_b.txt'),'w')
def pr(*a): print(*a); print(*a,file=o_)
pr('Groupe exclu (sigma_MOND >= sigma_obs) :',excl)
pr('Q* (principal, rhobar(<R_last), sigma=Vmax/sqrt2) = %.5e  (%s) ; Q*_bas = %.5e'%(Qs0,nQs0,Qbas))
pr('Q*_2 (densite locale) = %.5e (%s) ; Q*_3 (sigma Jeans) = %.5e (%s)'%(Qs2,nQs2,Qs3,nQs3))
pr('5 plus bas Q0 :',sorted([(g['name'],'%.4e'%g['Q0']) for g in GAL],key=lambda t:float(t[1]))[:5])
pr('5 plus bas Q2 :',sorted([(g['name'],'%.4e'%g['Q2']) for g in GAL],key=lambda t:float(t[1]))[:5])
pr('5 plus bas Q3 :',sorted([(g['name'],'%.4e'%g['Q3']) for g in GAL],key=lambda t:float(t[1]))[:5])
pr('\nAMAS : nom c R200f R200(rho_c(z)) M_NFW(<R500)/MHSE500 f_b sigma rmax | Q(5kpc) Q(R500) | r_s : principal bas var2 var3')
for o in CL:
    pr('  %-8s %.2f %.3f %.3f %.3f %.3f %6.0f %5.0f | %.3e %.3e | %6.2f %6.2f %6.2f %6.2f'%(o['name'],o['H'].c,o['R200f'],o['R200z'],o['M500ratio'],o['fb'],o['sig'],o['rmax'],o['Q5'],o['Qmax'],o['rs_0'],o['rs_bas'],o['rs_2'],o['rs_3']))
pr('\nGROUPES : nom alias M200 c R200 f_b sigma Rproj | Q(5kpc) Q(Rproj) | r_s : principal bas var2 var3')
for o in GR:
    pr('  %-9s %-12s %.3e %.2f %6.0f %.4f %4.0f %4.0f | %.3e %.3e | %6.1f %6.1f %6.1f %6.1f'%(o['name'],o['alias'],o['M200'],o['c'],o['R200'],o['fb'],o['sig'],o['rmax'],o['Q5'],o['Qmax'],o['rs_0'],o['rs_bas'],o['rs_2'],o['rs_3']))
pr('\nQ(5 kpc) var2 / var3 :')
for o in CL+GR: pr('  %-9s %.3e %.3e'%(o['name'],o['Q5_2'],o['Q5_3']))
pr('\nVERDICTS')
for var,lab in (('0','principal Q*'),('bas','var1 Q*_bas'),('2','var2 densite locale'),('3','var3 sigma Jeans')):
    r=RES[var]; pr('  %-22s r_s,max(amas)=%.2f kpc  r_s,max(groupes)=%.1f kpc  N_g,30=%d  -> %s'%(lab,r['rsmax_cl'],r['rsmax_gr'],r['Ng30'],r['verd']))
pr('\nVARIANTE 4 : r_s,gal (kpc) quantiles 0,10,25,50,75,90,100 :',np.round(np.percentile(rsg,[0,10,25,50,75,90,100]),2))
pr('  r_s,gal/R_last :',np.round(np.percentile(rsg/rl,[0,10,25,50,75,90,100]),3))
pr('  r_s,gal/R200 :',np.round(np.percentile(rsg/r2,[0,10,25,50,75,90,100]),3))
pr('  N(r_s,gal>R200)=%d ; N(r_s,gal>100 kpc)=%d ; N(r_s,gal>2 R_last)=%d'%((rsg>r2).sum(),(rsg>100).sum(),(rsg>2*rl).sum()))
pr('  plus grands :',sorted([(g['name'],round(g['rsg']),round(g['Rl'],1)) for g in GAL],key=lambda t:-t[1])[:5])
pr('  plus petits :',sorted([(g['name'],round(g['rsg'],1),round(g['Rl'],1)) for g in GAL],key=lambda t:t[1])[:5])
o_.close()
np.savez(os.path.join(OUT,'valeurs_V_809_b.npz'),Qs=[Qs0,Qbas,Qs2,Qs3],gal=[g['name'] for g in GAL],Q0=[g['Q0'] for g in GAL],
         rsg=rsg,Rl=rl,cl=[o['name'] for o in CL],rs_cl=[[o['rs_'+v] for v in ('0','bas','2','3')] for o in CL],
         gr=[o['name'] for o in GR],rs_gr=[[o['rs_'+v] for v in ('0','bas','2','3')] for o in GR])

# ---------------- figure ----------------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(13,5.6),gridspec_kw=dict(width_ratios=[1.25,1]))
ax=axs[0]
rgrid=np.geomspace(0.1,3000,400)
lo=np.full_like(rgrid,np.inf); hi=np.full_like(rgrid,-np.inf)
for g in GAL:
    m=rgrid<=g['Rl']; q=fc*g['H'].rhobar(rgrid[m])/g['sig']**3
    lo[m]=np.minimum(lo[m],q); hi[m]=np.maximum(hi[m],q)
m=np.isfinite(lo)
ax.fill_between(rgrid[m],lo[m],hi[m],color='#2a6fb0',alpha=.15,lw=0,label='SPARC : enveloppe de Q(r), r ≤ R_last (175)')
ex=[nQs0,'NGC2841','DDO154','NGC3198','UGC02885']
for nm,ls in zip(ex,['-','--','-.',':',(0,(6,2,1,2,1,2))]):
    g=[g for g in GAL if g['name']==nm][0]; rr=np.geomspace(0.1,g['Rl'],200)
    ax.plot(rr,fc*g['H'].rhobar(rr)/g['sig']**3,c='#2a6fb0',ls=ls,lw=1.2,label='%s (R_last=%.0f kpc)'%(nm,g['Rl']))
    ax.plot(g['Rl'],g['Q0'],'o',c='#2a6fb0',ms=4)
for o in CL:
    rr=np.geomspace(5,o['rmax'],200); ax.plot(rr,Qf(o,'0')(rr),c='#7b3fa0',lw=.9,alpha=.8)
for o in GR:
    rr=np.geomspace(5,o['rmax'],200); ax.plot(rr,Qf(o,'0')(rr),c='#d08a00',lw=.9,alpha=.9)
ax.plot([],[],c='#7b3fa0',label='X-COP (12), 5 kpc – R500'); ax.plot([],[],c='#d08a00',label='groupes (9), 5 kpc – R_proj')
ax.axhline(Qs0,c='k',ls='--',lw=1.2,label='Q* = %.3g (%s)'%(Qs0,nQs0)); ax.axhline(Qbas,c='k',ls=':',lw=1,label='Q*_bas')
ax.axvline(10,c='grey',lw=.8); ax.axvline(30,c='grey',lw=.8,ls=':')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('r [kpc]'); ax.set_ylabel(r'Q(r) = $\bar\rho_c(<r)/\sigma^3$  [M$_\odot$ kpc$^{-3}$ (km/s)$^{-3}$]')
ax.set_xlim(0.1,3000); ax.set_ylim(1e-6,1e5); ax.grid(alpha=.3,which='both',lw=.4); ax.legend(fontsize=7,loc='lower left')
ax.set_title('Q(r), convention principale',fontsize=10)
ax=axs[1]
for o in CL:
    rr=np.geomspace(5,o['rmax'],200); ax.plot(rr,Qf(o,'0')(rr),c='#7b3fa0',lw=.9)
for o in GR:
    rr=np.geomspace(5,o['rmax'],200); ax.plot(rr,Qf(o,'0')(rr),c='#d08a00',lw=.9)
    if o['rs_0']>0: ax.plot(o['rs_0'],Qs0,'o',c='#d08a00',ms=4)
    ax.annotate(o['name'],(o['rmax'],o['Qmax']),fontsize=6,color='#a06a00')
for o in CL:
    if o['rs_0']>0: ax.plot(o['rs_0'],Qs0,'s',c='#7b3fa0',ms=4)
ax.axhline(Qs0,c='k',ls='--',lw=1.2); ax.axhline(Qbas,c='k',ls=':',lw=1)
ax.axvline(10,c='grey',lw=.8); ax.axvline(30,c='grey',lw=.8,ls=':')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('r [kpc]'); ax.grid(alpha=.3,which='both',lw=.4)
r=RES['0']; ax.set_title('amas et groupes : r_s,max amas = %.1f kpc, groupes = %.0f kpc, N_g,30 = %d → %s'%(r['rsmax_cl'],r['rsmax_gr'],r['Ng30'],r['verd']),fontsize=8.5)
fig.suptitle('809b-V : Q(r) au cœur des amas et des groupes (points : r_s, où Q = Q*)',fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'Q_r_809V_b.png'),dpi=140)
