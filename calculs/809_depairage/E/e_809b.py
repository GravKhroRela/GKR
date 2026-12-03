import numpy as np, glob, os, csv
from scipy.optimize import brentq
from scipy.integrate import quad
G=6.674e-11; Ms=1.989e30; kpc=3.0857e19; h=0.674; H0=67.4; fcd=0.84
H=H0*1e3/(1e3*kpc); rc=3*H**2/(8*np.pi*G)
conv=kpc**3/Ms*1e9   # rho[kg/m3]/s[m/s]^3 -> Msun kpc^-3 (km/s)^-3
def cDM(M200): return 10**(0.905-0.101*np.log10(M200*h/1e12))
def prof(M200,c):
    R2=(3*M200*Ms/(4*np.pi*200*rc))**(1/3); rs=R2/c; mc=np.log(1+c)-c/(1+c)
    Mof=lambda x: M200*Ms*(np.log(1+x/rs)-(x/rs)/(1+x/rs))/mc
    rho=lambda x: M200*Ms/(4*np.pi*rs**3*mc)/((x/rs)*(1+x/rs)**2)
    return Mof,rho,R2,rs
def sjeans(Mof,rho,r):  # isotropic Jeans sigma(r)
    return np.sqrt(quad(lambda x: rho(x)*G*Mof(x)/x**2,r,200*r,limit=200)[0]/rho(r))
def M200_of(Ms_):
    f=lambda lM: np.log10(2*0.0351/((10**(lM-11.590))**-1.376+(10**(lM-11.590))**0.608)*10**lM)-np.log10(Ms_)
    return 10**brentq(f,6,16)
meta={}
for line in open('donnees/sparc/SPARC_Lelli2016c.mrt',encoding='latin-1'):
    f=line.split()
    if len(f)>=19 and f[1].isdigit() and f[17].isdigit(): meta[f[0]]=float(f[7])
def Qmean(Mof,fc,s,r): return 3*fc*Mof(r)/(4*np.pi*r**3)/s**3*conv
def Qloc(rho,fc,s,r): return fc*rho(r)/s**3*conv
gal=[]
for fn in sorted(glob.glob('donnees/sparc/rotmod/*_rotmod.dat')):
    n=os.path.basename(fn).replace('_rotmod.dat',''); rl=np.loadtxt(fn)[-1,0]*kpc
    M2=M200_of(0.5*meta[n]*1e9); Mof,rho,R2,rs=prof(M2,cDM(M2)); s=np.sqrt(G*Mof(2.1626*rs)/(2.1626*rs))/np.sqrt(2)
    gal.append((n,rl,Mof,rho,s))
Qs={'moy':min(Qmean(g[2],fcd,g[4],g[1]) for g in gal),'loc':min(Qloc(g[3],fcd,g[4],g[1]) for g in gal),
    'jeans':min(Qmean(g[2],fcd,sjeans(g[2],g[3],g[1]),g[1]) for g in gal)}
print("Q* :",{k:"%.4g"%v for k,v in Qs.items()})
objs=[]
for x in csv.DictReader(l for l in open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv') if not l.startswith('#')):
    M2=float(x['MHSE200'])*1e14; Mof,rho,R2,rs=prof(M2,float(x['c200'])); fb=float(x['fgas200'])+0.010
    objs.append(('A '+x['name'],Mof,rho,1-fb,np.sqrt(G*M2*Ms/(2*R2)),float(x['R500_Mpc'])*1e3*kpc))
for g in csv.DictReader(open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/auteur_milgrom10_groups.csv')):
    if float(g['sigma_MOND_kms'])>=float(g['sigma_obs_kms']): continue
    R=float(g['R_proj_kpc'])*kpc; Md=10**float(g['log10_Mdyn']); Mb=10**float(g['log10_Mstar'])/(1-float(g['f_gas']))
    # (1-fb) M_NFW(<R) = Md-Mb with fb = Mb/M_NFW(<R) => M_NFW(<R) = Md
    M2=brentq(lambda m: prof(m,cDM(m))[0](R)/Ms-Md,1e11,1e16); Mof,rho,R2,rs=prof(M2,cDM(M2))
    objs.append(('G '+g['name'],Mof,rho,1-Mb/Md,float(g['sigma_obs_kms'])*1e3,R))
def rsoft(Qf,Rmax,Qst):
    rr=np.geomspace(5*kpc,Rmax,400); q=np.array([Qf(r) for r in rr]); idx=np.where(q>=Qst)[0]
    return 0.0 if len(idx)==0 else rr[idx.max()]/kpc
for lab,Qst,fun in (("principal",Qs['moy'],'moy'),("V1 Q*bas",Qs['moy']*10**-0.02,'moy'),("V2 local",Qs['loc'],'loc'),("V3 Jeans",Qs['jeans'],'jeans')):
    res=[]
    for (nm,Mof,rho,fc,s,Rm) in objs:
        if fun=='moy': Qf=lambda r: Qmean(Mof,fc,s,r)
        elif fun=='loc': Qf=lambda r: Qloc(rho,fc,s,r)
        else: Qf=lambda r: Qmean(Mof,fc,sjeans(Mof,rho,r),r)
        res.append((nm,rsoft(Qf,Rm,Qst)))
    A=[r for n,r in res if n[0]=='A']; Gp=[r for n,r in res if n[0]=='G']
    v="PASSE" if max(A+Gp)<=10 else ("PARTIEL" if max(A)<=10 and sum(r>30 for r in Gp)<=2 else "ECHOUE")
    print(f"{lab}: r_s amas max {max(A):.0f} kpc ; groupes {[round(r) for r in Gp]} ; verdict {v}")
# V4 galaxies soft radius
rg=[]
for (n,rl,Mof,rho,s) in gal:
    f=lambda r: Qmean(Mof,fcd,s,r)-Qs['moy']
    rg.append(brentq(f,rl,5e4*kpc)/kpc if f(rl)>=0 else rl/kpc)
rg=np.array(rg); print("V4 r_s,gal kpc : min %.0f med %.0f p90 %.0f max %.0f"%(rg.min(),np.median(rg),np.percentile(rg,90),rg.max()))
