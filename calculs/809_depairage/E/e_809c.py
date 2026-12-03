import numpy as np, glob, os, csv
from scipy.optimize import brentq
from scipy.integrate import quad
G=6.674e-11; Ms=1.989e30; kpc=3.0857e19; a0=1.132e-10; B=6*a0
Dl=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
def glaw(gN):
    y=brentq(lambda y: 2*B*(y-Dl(y))-gN,0,1e9); return B*(2*y-Dl(y))
# SPARC sigma
sS=[]
for line in open('donnees/sparc/SPARC_Lelli2016c.mrt',encoding='latin-1'):
    f=line.split()
    if len(f)>=19 and f[1].isdigit() and f[17].isdigit():
        vf=float(f[15]); n=f[0]
        if vf<=0: vf=np.loadtxt(f'donnees/sparc/rotmod/{n}_rotmod.dat')[:,1].max()
        sS.append((n,vf/np.sqrt(2)))
print("check NGC2403 Vflat/sqrt2*sqrt2 =",[round(s*np.sqrt(2),1) for n,s in sS if n=='NGC2403'])
sv=np.sort([s for n,s in sS])
def nfw_rs(c,rD,MD):
    rs=rD/c; mc=np.log(1+c)-c/(1+c); M0=MD/mc
    Mof=lambda x: M0*(np.log(1+x/rs)-(x/rs)/(1+x/rs)); rho=lambda x: M0/(4*np.pi*rs**3)/((x/rs)*(1+x/rs)**2)
    return Mof,rho
def sJ(Mof,rho,r,Rmax,Mext=lambda x:0):
    v=quad(lambda t: (lambda x: rho(x)*G*(Mof(x)+Mext(x))/x)(np.exp(t)),np.log(r),np.log(Rmax),limit=500,epsrel=1e-8)[0]
    return np.sqrt(v/rho(r))
F=[]
for g in csv.DictReader(l for l in open('donnees/donnees_web/gastaldello07_table4.csv') if not l.startswith('#')):
    rD=float(g['r_D_kpc'])*kpc; MD=float(g['M_D_1e13'])*1e13*Ms; Mst=float(g['LK_1e11'])*1e11*Ms
    Mb=float(g['fgas_D'])*MD+Mst; ratio=glaw(G*Mb/rD**2)*rD**2/G/MD
    Mof,rho=nfw_rs(float(g['c_D']),rD,MD)
    Mh=lambda x,Mst=Mst: Mst*x**2/(x+5*kpc)**2
    F.append(('G '+g['name'],Mof,rho,rD,ratio,Mh))
for x in csv.DictReader(l for l in open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv') if not l.startswith('#')):
    R2=float(x['R200_Mpc'])*1e3*kpc; Mof,rho=nfw_rs(float(x['c200']),R2,float(x['MHSE200'])*1e14*Ms)
    F.append(('A '+x['name'],Mof,rho,float(x['R500_Mpc'])*1e3*kpc,0.0,lambda x:0))
req=[f for f in F if f[0][0]=='A' or f[4]<0.8]
print("groupes exigeant le fige:",sum(1 for f in req if f[0][0]=='G'),"/",sum(1 for f in F if f[0][0]=='G'),
      " exclus:",[(f[0],round(f[4],2)) for f in F if f[0][0]=='G' and f[4]>=0.8])
print("ratios M_MOND/M_D:",[(f[0][2:],round(f[4],2)) for f in F if f[0][0]=='G'])
def prof(f,var):
    rr=np.geomspace(10*kpc,f[3],60)
    return rr,np.array([sJ(f[1],f[2],r,100*f[3],f[5] if var else (lambda x:0))/1e3 for r in rr])
for var in (0,1):
    P={f[0]:prof(f,var) for f in req}
    mins={k:v[1].min() for k,v in P.items()}
    sF=min(mins.values()); kmin=min(mins,key=mins.get)
    nok=int(np.sum(sv<sF*10**-0.02))
    print(f"\n{'NFW seul' if not var else 'avec centrale'} : sigma*_F = {sF:.0f} km/s ({kmin}) ; N_S,ok = {nok}/175")
    print("  min sigma_J par objet:",sorted((round(v),k) for k,v in mins.items())[:8])
    if nok>=158: print("  verdict PASSE"); continue
    sst=sv[157]*10**0.02
    rs={k:(v[0][v[1]<sst].max()/kpc if np.any(v[1]<sst) else 0) for k,v in P.items()}
    Na=sum(1 for k,r in rs.items() if k[0]=='A' and r>10); Ng=sum(1 for k,r in rs.items() if k[0]=='G' and r>10)
    print(f"  sigma* = {sst:.0f} ; N_a={Na} ; N_g={Ng} ; r_s groupes:",{k[2:]:round(r) for k,r in rs.items() if k[0]=='G'})
    print("  verdict", "PARTIEL" if Na==0 and Ng<=2 else "ECHOUE")
print("\nsigma_S les plus hauts:",sorted(sS,key=lambda x:-x[1])[:8])
