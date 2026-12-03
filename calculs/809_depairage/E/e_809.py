import json, numpy as np
G=6.674e-11; Ms=1.989e30; kpc=3.0857e19; a0=1.132e-10
exec(open('calculs/807_carte_separation/E/e_807.py').read().split("gcs_cache={}")[0].split("fcd=0.84")[1].join(["fcd=0.84",""]) if False else "")
# rebuild minimal pieces
from scipy.optimize import brentq
import glob, os
fcd=0.84; h=0.674; H0=67.4
meta={}
for line in open('donnees/sparc/SPARC_Lelli2016c.mrt',encoding='latin-1'):
    f=line.split()
    if len(f)>=19 and f[1].isdigit() and f[17].isdigit(): meta[f[0]]=float(f[7])
def M200_of(Ms_):
    f=lambda lM: np.log10(2*0.0351/((10**(lM-11.590))**-1.376+(10**(lM-11.590))**0.608)*10**lM)-np.log10(Ms_)
    return 10**brentq(f,6,16)
def nfw(M200):
    H=H0*1e3/(1e3*kpc); rc=3*H**2/(8*np.pi*G)
    c=10**(0.905-0.101*np.log10(M200*h/1e12)); R2=(3*M200*Ms/(4*np.pi*200*rc))**(1/3); rs=R2/c; mc=np.log(1+c)-c/(1+c)
    Mof=lambda x: M200*Ms*(np.log(1+x/rs)-(x/rs)/(1+x/rs))/mc
    return Mof, np.sqrt(G*Mof(2.1626*rs)/(2.1626*rs))
S=[]
for fn in sorted(glob.glob('donnees/sparc/rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.loadtxt(fn); r=d[-1,0]*kpc
    Vb2=max(abs(d[-1,3])*d[-1,3]+0.5*abs(d[-1,4])*d[-1,4]+0.7*abs(d[-1,5])*d[-1,5],0)*1e6
    Mof,vmax=nfw(M200_of(0.5*meta[name]*1e9)); s=vmax/np.sqrt(2)
    rho=3*fcd*Mof(r)/(4*np.pi*r**3); S.append((name,s/1e3,rho/s**3,s*s/(Vb2/r*r)))
F=[]
X=[l.strip().split(',') for l in open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv') if not l.startswith('#')]
hd=X[0]; X=[dict(zip(hd,x)) for x in X[1:]]
for x in X:
    s=np.sqrt(G*float(x['MHSE200'])*1e14*Ms/(2*float(x['R200_Mpc'])*1e3*kpc))
    for R_,M_,fg,fs in (('R500_Mpc','MHSE500','fgas500',0.012),('R200_Mpc','MHSE200','fgas200',0.010)):
        M=float(x[M_])*1e14*Ms; Mb=(float(x[fg])+fs)*M; R=float(x[R_])*1e3*kpc
        F.append(('X'+x['name']+R_[:4],s/1e3,3*(M-Mb)/(4*np.pi*R**3)/s**3,s*s/(G*Mb/R)))
Gr=[l.strip().split(',') for l in open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/auteur_milgrom10_groups.csv')]
gh=Gr[0]; Gr=[dict(zip(gh,g)) for g in Gr[1:]]
for reading in ('fgas_de_Mdyn','fgas_de_Mb'):
  FF=list(F)
  for g in [g for g in Gr if float(g["sigma_MOND_kms"])<float(g["sigma_obs_kms"])]:
    s=float(g['sigma_obs_kms'])*1e3; R=float(g['R_proj_kpc'])*kpc; Md=10**float(g['log10_Mdyn'])*Ms; Mst=10**float(g['log10_Mstar'])*Ms; fg=float(g['f_gas'])
    Mb=Mst+fg*Md if reading=='fgas_de_Mdyn' else Mst/(1-fg)
    FF.append(('G'+g['name'],s/1e3,3*(Md-Mb)/(4*np.pi*R**3)/s**3,s*s/(G*Mb/R)))
  print("== lecture",reading," groupes sigma_MOND<sigma_obs :",sum(float(g['sigma_MOND_kms'])<float(g['sigma_obs_kms']) for g in Gr),"/",len(Gr))
  for k,lab,sense in ((1,'sigma',+1),(2,'Q',-1)):
    sv=np.array([x[k] for x in S]); fv=np.array([x[k] for x in FF])
    if sense>0: thr=fv.min(); ok=np.sum(sv<thr); marg=np.log10(fv.min()/sv.max())
    else: thr=fv.max(); ok=np.sum(sv>thr); marg=np.log10(sv.min()/fv.max())
    print(f"  {lab}: S [{sv.min():.3g},{sv.max():.3g}] med {np.median(sv):.3g} ; F [{fv.min():.3g},{fv.max():.3g}] ; marge {marg:+.2f} dex ; N_S,ok={ok}/175")
  print("  groupes sigma:",sorted(round(x[1]) for x in FF if x[0][0]=='G'))
  nu_s=np.array([x[3] for x in S]); nu_f=np.array([x[3] for x in FF]); print(f"  nu S med {np.median(nu_s):.2f} [{nu_s.min():.2f},{nu_s.max():.2f}] ; F [{nu_f.min():.2f},{nu_f.max():.2f}]")
