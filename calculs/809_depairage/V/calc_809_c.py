# 809c-V : sigma observe, seuil sigma* (protocole PROTOCOLE_809c.md). Derivation independante.
import numpy as np, glob, os
from scipy.optimize import brentq
from scipy.integrate import quad
SP='donnees/sparc/'
GA='donnees/donnees_web/gastaldello07_table4.csv'
XC='donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv'
OUT=os.path.dirname(os.path.abspath(__file__))
G=6.67430e-11; Msun=1.98892e30; kpc=3.085677581e19; Mpc=1e3*kpc; km=1e3
a0=1.132e-10; B=6*a0
lg=np.log10
def mfun(x): return np.log1p(x)-x/(1+x)

# ---------------- loi ----------------
def Dy(y): return y/(np.sqrt(1+9*y*y)+3*y)          # = y(sqrt(1+9y^2)-3y), forme stable
def glaw(gN):
    y=brentq(lambda t: lg(2*B*(t-Dy(t)))-lg(gN),1e-12,1e12,xtol=1e-14,rtol=1e-14)
    return B*(2*y-Dy(y))

# ---------------- objets : NFW (+ Hernquist optionnel) ----------------
class Obj:
    def __init__(s,name,kind,Mtot,c,RD,Rmax,Ms=0.0,aH=5.0):
        s.name=name; s.kind=kind; s.Mtot=Mtot; s.c=c; s.RD=RD; s.rs=RD/c; s.Rmax=Rmax
        s.Ms=Ms; s.aH=aH; s.rout=100*RD
    def rho(s,r): x=r/s.rs; return 1/(x*(1+x)**2)                   # forme (normalisation sans effet)
    def MN(s,r): return s.Mtot*mfun(r/s.rs)/mfun(s.c)                # Msun, r kpc
    def MH(s,r): return s.Ms*r*r/(r+s.aH)**2
    def sig(s,r,hern=False):
        """sigma 1D Jeans isotrope, traceur NFW, potentiel NFW (+Hernquist), sigma(100 R_D)=0 (km/s)"""
        r=np.atleast_1d(np.asarray(r,float)); out=np.empty_like(r)
        GG=G*Msun/kpc/km**2   # G en kpc (km/s)^2 / Msun
        f=lambda t: s.rho(t)*GG*(s.MN(t)+(s.MH(t) if hern else 0.0))/t**2
        for i,ri in enumerate(r):
            pts=[p for p in (s.rs,s.RD,10*s.RD) if ri<p<s.rout]
            I=quad(f,ri,s.rout,points=pts or None,limit=500,epsabs=0,epsrel=1e-10)[0]
            out[i]=np.sqrt(I/s.rho(ri))
        return out

def minsig(o,hern=False,n=400):
    r=np.geomspace(10.0,o.Rmax,n); s=o.sig(r,hern)
    i=int(np.argmin(s))
    if 0<i<n-1:   # raffinement local
        from scipy.optimize import minimize_scalar
        m=minimize_scalar(lambda t: o.sig(t,hern)[0],bounds=(r[i-1],r[i+1]),method='bounded',options=dict(xatol=1e-6))
        return m.fun,m.x
    return s[i],r[i]

def r_s(o,sst,hern=False,n=600):
    """plus grand r de ]0,R] avec sigma_J(r)<sst (0 si aucun)"""
    r=np.geomspace(0.01,o.Rmax,n); s=o.sig(r,hern); ok=s<sst
    if not ok.any(): return 0.0
    i=np.where(ok)[0][-1]
    if i==n-1: return o.Rmax
    return brentq(lambda t: o.sig(t,hern)[0]-sst,r[i],r[i+1],xtol=1e-8)

# ---------------- SPARC ----------------
GAL=[]
for l in open(SP+'SPARC_Lelli2016c.mrt'):
    f=l.split()
    if len(f)>=18 and f[1].isdigit() and len(f[0])>1:
        try: vf=float(f[15])
        except ValueError: continue
        GAL.append(dict(name=f[0],Vflat=vf))
assert len(GAL)==175, len(GAL)
chk=[g for g in GAL if g['name']=='NGC2403'][0]['Vflat']
NV0=[]
for g in GAL:
    if g['Vflat']>0: g['sig']=g['Vflat']/np.sqrt(2); g['src']='Vflat'
    else:
        d=np.atleast_2d(np.loadtxt(SP+'rotmod/%s_rotmod.dat'%g['name'],comments='#',usecols=range(3)))
        g['sig']=d[:,1].max()/np.sqrt(2); g['src']='maxVobs'; NV0.append(g['name'])
sS=np.array([g['sig'] for g in GAL]); order=np.argsort(sS,kind='stable'); sSs=sS[order]

# ---------------- groupes Gastaldello 07 ----------------
L=[l.strip() for l in open(GA) if l.strip() and not l.startswith('#')]; hd=L[0].split(',')
GR=[]; ctl=[]
rhoc70=3*(70e3/Mpc)**2/(8*np.pi*G)
for l in L[1:]:
    v=dict(zip(hd,l.split(',')))
    De=float(v['Delta']); c=float(v['c_D']); RD=float(v['r_D_kpc']); MD=float(v['M_D_1e13'])*1e13
    fg=float(v['fgas_D']); LK=float(v['LK_1e11'])*1e11
    Mb=fg*MD+1.0*LK
    gN=G*Mb*Msun/(RD*kpc)**2; g=glaw(gN); MM=g*(RD*kpc)**2/G/Msun
    ratio=MM/MD
    # information : coherence M_D vs Delta rho_c(H0=70) 4/3 pi r_D^3
    Mdef=De*rhoc70*4/3*np.pi*(RD*kpc)**3/Msun
    rec=dict(name=v['name'],De=De,c=c,RD=RD,MD=MD,fg=fg,LK=LK,Mb=Mb,gN=gN,g=g,MM=MM,ratio=ratio,fig=ratio<0.8,Mdef_ratio=Mdef/MD)
    ctl.append(rec)
    if rec['fig']: GR.append(Obj(v['name'],'g',MD,c,RD,RD,Ms=LK))

# ---------------- amas X-COP ----------------
L=[l.strip() for l in open(XC) if l.strip() and not l.startswith('#')]; hd=L[0].split(',')
CL=[]
for l in L[1:]:
    v=dict(zip(hd,l.split(',')))
    CL.append(Obj(v['name'],'a',float(v['MHSE200'])*1e14,float(v['c200']),float(v['R200_Mpc'])*1e3,float(v['R500_Mpc'])*1e3))

# ---------------- critere ----------------
FIG=GR+CL
for o in FIG:
    o.smin,o.rmin=minsig(o)
    o.s10=o.sig(10.0)[0]; o.sR=o.sig(o.Rmax)[0]
iF=int(np.argmin([o.smin for o in FIG])); sF=FIG[iF].smin
seuil=sF*10**-0.02
NSok=int((sS<seuil).sum())
PASSE=NSok>=158
sst=sSs[157]*10**0.02; gal158=GAL[order[157]]['name']
for o in FIG: o.rS=r_s(o,sst)
Na=sum(o.rS>10 for o in CL); Ng=sum(o.rS>10 for o in GR)
verd='PASSE' if PASSE else ('PARTIEL' if (Na==0 and Ng<=2) else 'ECHOUE')

# ---------------- variante galaxie centrale (groupes ; amas sans L_K dans les donnees) ----------------
for o in GR:
    o.sminH,o.rminH=minsig(o,True); o.s10H=o.sig(10.0,True)[0]; o.rsH=r_s(o,sst,True)
# seuil variante : groupes avec Hernquist, amas NFW seul (pas de L_K)
smH=[o.sminH for o in GR]+[o.smin for o in CL]; iH=int(np.argmin(smH)); sFH=smH[iH]
NSokH=int((sS<sFH*10**-0.02).sum())
NgH=sum(o.rsH>10 for o in GR)
verdH='PASSE' if NSokH>=158 else ('PARTIEL' if (Na==0 and NgH<=2) else 'ECHOUE')

# ---------------- sortie ----------------
fo=open(os.path.join(OUT,'resultats_V_809_c.txt'),'w')
def pr(*a): print(*a); print(*a,file=fo)
pr('Verification MRT : NGC2403 V_flat =',chk,'km/s ; N galaxies =',len(GAL))
pr('V_flat = 0 -> max(V_obs)/sqrt2 pour %d galaxies :'%len(NV0),' '.join(NV0))
pr('glaw test : gN=1e-12 -> g=%.4e (sqrt(a0 gN)=%.4e) ; gN=1e-8 -> g-gN=%.4e (a0=%.3e)'%(glaw(1e-12),np.sqrt(a0*1e-12),glaw(1e-8)-1e-8,a0))
pr('\nCONTROLE FIGE REQUIS (groupes Gastaldello 07)')
pr('  nom          Delta  c   r_D   M_D[1e13] fgas  L_K[1e11]  M_b[1e13]  gN/a0   g/a0   M_MOND[1e13] ratio  fige?  M(Delta rho_c70)/M_D')
for r in ctl:
    pr('  %-11s %5.0f %4.1f %4.0f %8.2f %6.3f %6.2f %9.3f %8.3f %7.3f %9.3f %7.3f  %-4s %6.3f'%(r['name'],r['De'],r['c'],r['RD'],r['MD']/1e13,r['fg'],r['LK']/1e11,r['Mb']/1e13,r['gN']/a0,r['g']/a0,r['MM']/1e13,r['ratio'],'oui' if r['fig'] else 'NON',r['Mdef_ratio']))
pr('  F_g : %d groupes ; exclus :'%len(GR),[r['name'] for r in ctl if not r['fig']])
pr('\nSIGMA_J (NFW seul, Jeans isotrope, sigma(100 R_D)=0), km/s')
pr('  nom          type  R[kpc]  sig(10kpc) min_sig  r_min  sig(R)  r_s[kpc]')
for o in FIG:
    pr('  %-11s %s  %6.0f  %7.1f  %7.1f  %6.1f  %6.1f  %7.2f'%(o.name,o.kind,o.Rmax,o.s10,o.smin,o.rmin,o.sR,o.rS))
pr('\nsigma*_F = %.2f km/s (%s, r=%.1f kpc) ; sigma*_F x 10^-0.02 = %.2f km/s'%(sF,FIG[iF].name,FIG[iF].rmin,seuil))
pr('N_S,ok = %d (seuil 158)'%NSok)
pr('158e sigma_S = %.2f km/s (%s) ; sigma* = %.2f km/s'%(sSs[157],gal158,sst))
pr('N_a = %d ; N_g = %d -> VERDICT : %s'%(Na,Ng,verd))
pr('Galaxies rangs 153-163 (sigma_S croissant) :')
for k in range(152,163): pr('   %3d %-10s %.2f %s'%(k+1,GAL[order[k]]['name'],sSs[k],GAL[order[k]]['src']))
pr('6 plus grands sigma_S :',[(GAL[order[k]]['name'],round(sSs[k],2)) for k in range(169,175)])
pr('Galaxies avec sigma_S >= seuil :',[(GAL[order[k]]['name'],round(sSs[k],2)) for k in range(175) if sSs[k]>=seuil])
pr('6 objets figes les plus bas (min sigma_J) :',sorted([(o.name,round(o.smin,2)) for o in FIG],key=lambda t:t[1])[:6])
pr('\nVARIANTE galaxie centrale (Hernquist M*=L_K, a=5 kpc ; groupes seulement)')
for o in GR: pr('  %-11s M*=%.2e  sig(10)=%.1f  min=%.1f (r=%.1f)  r_s=%.2f'%(o.name,o.Ms,o.s10H,o.sminH,o.rminH,o.rsH))
pr('  sigma*_F(var) = %.2f km/s (%s) ; N_S,ok(var) = %d ; N_g(var, sigma* principal) = %d -> %s'%(sFH,(GR+CL)[iH].name,NSokH,NgH,verdH))
fo.close()
np.savez(os.path.join(OUT,'valeurs_V_809_c.npz'),sS=sS,gal=[g['name'] for g in GAL],sF=sF,sst=sst,NSok=NSok,
         fig=[o.name for o in FIG],smin=[o.smin for o in FIG],rs=[o.rS for o in FIG])

# ---------------- figure ----------------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
CG='#2a6fb0'; CA='#c8580c'; CK='#333333'
fig,axs=plt.subplots(1,2,figsize=(13,5.4),gridspec_kw=dict(width_ratios=[1.6,1]),sharey=True)
ax=axs[0]
for o in FIG:
    rr=np.geomspace(1,o.Rmax,150); col=CG if o.kind=='g' else CA
    ax.plot(rr,o.sig(rr),c=col,lw=1.1,alpha=.9)
    ax.plot(o.rmin,o.smin,'o',ms=3.5,c=col)
for o in GR:
    rr=np.geomspace(1,o.Rmax,120); ax.plot(rr,o.sig(rr,True),c=CG,lw=.8,ls=':',alpha=.8)
ax.plot([],[],c=CG,label='groupes F_g (%d), NFW seul, r ≤ r_Δ'%len(GR))
ax.plot([],[],c=CG,ls=':',label='groupes + galaxie centrale (variante)')
ax.plot([],[],c=CA,label='amas X-COP (%d), r ≤ R500'%len(CL))
ax.axvspan(1,10,color='grey',alpha=.12,lw=0); ax.text(1.15,25,'cœur < 10 kpc\n(hors critère)',fontsize=7.5,color=CK)
ax.axhline(sF,c=CK,ls='--',lw=1.1,label='σ*_F = %.0f km/s (%s)'%(sF,FIG[iF].name))
ax.axhline(sst,c=CK,ls=':',lw=1.1,label='σ* (158ᵉ σ_S × 10^0,02) = %.0f km/s'%sst)
ax.set_xscale('log'); ax.set_xlim(1,1500); ax.set_ylim(0,1300)
ax.set_xlabel('r [kpc]'); ax.set_ylabel('σ [km/s]'); ax.grid(alpha=.3,which='both',lw=.4); ax.legend(fontsize=7.5,loc='upper left')
ax.set_title('σ_J(r) de Jeans isotrope (points : minimum sur [10 kpc ; R])',fontsize=9.5)
ax=axs[1]
ax.hist(sS,bins=np.arange(0,240,8),orientation='horizontal',color='#6b8fb3',edgecolor='white',lw=.8)
ax.axhline(sF,c=CK,ls='--',lw=1.1); ax.axhline(sst,c=CK,ls=':',lw=1.1)
ax.set_xlabel('nombre de galaxies SPARC'); ax.grid(alpha=.3,lw=.4)
ax.set_title('σ_S = V_flat/√2 (175) : N_S,ok = %d → %s'%(NSok,verd),fontsize=9.5)
fig.suptitle('809c-V : dispersion des objets figés et des galaxies SPARC',fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'sigma_J_809V_c.png'),dpi=140)
