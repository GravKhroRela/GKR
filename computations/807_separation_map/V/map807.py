import numpy as np, glob, os, sys, json
from scipy.optimize import brentq
from scipy.integrate import quad
SP='data/sparc/'; XC='data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv'
OUT=os.path.dirname(os.path.abspath(__file__))
G=6.67430e-11; Msun=1.98892e30; kpc=3.085677581e19; Mpc=1e3*kpc
a0=1.132e-10; B=6*a0; h=0.674; H0=67.4e3/Mpc; fc=0.84
rhoc=3*H0**2/(8*np.pi*G)
# ---- law ----
def Dy(y): return y/(np.sqrt(1+9*y*y)+3*y)          # = y(sqrt(1+9y^2)-3y), stable form
def gN_y(y): return 2*B*(y-Dy(y))
def yof(gb): return brentq(lambda y: gN_y(y)-gb, 0, 1e9, xtol=1e-300, rtol=1e-15)
def dP_closed(gb):  # 2B^2[ ((1+9y^2)^{3/2}-1)/27 - y^3 - D^2/2 ]  = int_0^{gb} gD dgN
    y=yof(gb); d=Dy(y)
    return 2*B*B*(np.expm1(1.5*np.log1p(9*y*y))/27 - y**3 - d*d/2)
def dP_quad(gb):
    yb=yof(gb)
    dgN=lambda y: 2*B*(1-(np.sqrt(1+9*y*y)-6*y+9*y*y/np.sqrt(1+9*y*y)))
    return quad(lambda y: B*Dy(y)*dgN(y),0,yb,epsrel=1e-12,limit=500)[0]
def gcstar(gb): P=dP_closed(gb); return np.sqrt(gb*gb+2*P)-gb
def gD_of(gb): return B*Dy(yof(gb))
def Eeff(gb,pc): return -dP_closed(gb)+gb*pc+0.5*pc*pc
# calibration
cal=[]
for gb,ref in zip([1e-3,1e-2,.1,1,10,100],[.177,.284,.430,.614,.854,.979]):
    g=gb*a0; r=gcstar(g)/gD_of(g); cal.append((gb,ref,r,dP_closed(g)/dP_quad(g)-1,Eeff(g,gcstar(g))/a0**2,np.sqrt(4*gD_of(g)/3/a0)))
# ---- galaxies ----
mrt={}
for l in open(SP+'SPARC_Lelli2016c.mrt'):
    f=l.split()
    if len(f)==19 and f[1].isdigit(): mrt[f[0]]=dict(L=float(f[7])*1e9,Q=int(f[17]))
def moster(M): x=M/10**11.590; return 2*0.0351/(x**-1.376+x**0.608)
def M200_of(Ms): return 10**brentq(lambda lm: np.log10(moster(10**lm)*10**lm)-np.log10(Ms),6,17,xtol=1e-12)
def mfun(x): return np.log1p(x)-x/(1+x)
def nfw(M200):
    c=10**(0.905-0.101*np.log10(M200*h/1e12))
    R200=(3*M200*Msun/(4*np.pi*200*rhoc))**(1/3); rs=R200/c
    return c,R200,rs
gal=[]
for fn in sorted(glob.glob(SP+'rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.loadtxt(fn,comments='#',usecols=range(6)); d=np.atleast_2d(d)
    r=d[:,0]*kpc; Vg,Vd,Vb=d[:,3]*1e3,d[:,4]*1e3,d[:,5]*1e3
    Vbar2=Vg*np.abs(Vg)+0.5*Vd*np.abs(Vd)+0.7*Vb*np.abs(Vb)
    gb=Vbar2/r
    L=mrt[name]['L']; Ms=0.5*L; M200=M200_of(Ms); c,R200,rs=nfw(M200)
    x=r/rs; Menc=M200*Msun*mfun(x)/mfun(c)
    pc=fc*G*Menc/r**2
    rhos=M200*Msun/(4*np.pi*rs**3*mfun(c)); rho=rhos/(x*(1+x)**2)
    pc2=(4*np.pi/3)*G*fc*rho*r
    xm=brentq(lambda x: x*x/(1+x)**2 - mfun(x), 0.5, 10)   # max of V_NFW : x m'(x) = m(x)
    Vmax=np.sqrt(G*M200*Msun*mfun(xm)/mfun(c)/(xm*rs)); sig=Vmax/np.sqrt(2)
    ok=gb>0
    gs=np.array([gcstar(v) if v>0 else np.nan for v in gb])
    y=pc/gs; y2=pc2/gs
    iL=len(r)-1
    iG2=np.nanargmax(np.where(ok,y,np.nan)); iG2c=np.nanargmax(np.where(ok,y2,np.nan))
    gal.append(dict(name=name,Q=mrt[name]['Q'],L=L,M200=M200,c=c,R200=R200/kpc,sig=sig/1e3,
       G1=(gb[iL],pc[iL],y[iL],r[iL]/kpc), G2=(gb[iG2],pc[iG2],y[iG2],r[iG2]/kpc),
       C2G1=(gb[iL],pc2[iL],y2[iL]), C2G2=(gb[iG2c],pc2[iG2c],y2[iG2c]), nneg=int((~ok).sum())))
# ---- clusters ----
cl=[]
lines=[l for l in open(XC) if not l.startswith('#')]
hdr=lines[0].strip().split(',')
for l in lines[1:]:
    v=dict(zip(hdr,l.strip().split(',')))
    for tag,fs in (('500',0.012),('200',0.010)):
        R=float(v['R%s_Mpc'%tag])*Mpc; M=float(v['MHSE'+tag])*1e14*Msun
        Mb=(float(v['fgas'+tag])+fs)*M
        gb=G*Mb/R**2; pc=G*(M-Mb)/R**2
        M200=float(v['MHSE200'])*1e14*Msun; R200=float(v['R200_Mpc'])*Mpc
        cl.append(dict(name=v['name'],R=tag,gb=gb,pc=pc,y=pc/gcstar(gb),sig=np.sqrt(G*M200/(2*R200))/1e3))
# ---- criteria ----
cgb=np.array([c['gb'] for c in cl]); cpc=np.array([c['pc'] for c in cl]); cy=np.array([c['y'] for c in cl])
def S1(pts,lit=True):
    inc=[]
    for gb,pc in pts:
        if lit: bad=np.any((gb>=cgb)&(pc>=cpc))     # text of the protocol
        else:   bad=np.any((gb<=cgb)&(pc>=cpc))     # logically exact condition for non-decreasing F
        inc.append(bad)
    inc=np.array(inc); return int((~inc).sum()),inc
def S2(pts,off=0.0):
    sl=lambda g: np.floor((np.log10(g/a0)-off)/0.2+1e-12)
    cs=sl(cgb); inc=[]
    for gb,pc in pts: inc.append(np.any((cs==sl(gb))&(cpc<=pc)))
    inc=np.array(inc); return int((~inc).sum()),inc
P1=[(g['G1'][0],g['G1'][1]) for g in gal]; P2=[(g['G2'][0],g['G2'][1]) for g in gal]
PC1=[(g['C2G1'][0],g['C2G1'][1]) for g in gal]; PC2=[(g['C2G2'][0],g['C2G2'][1]) for g in gal]
res={}
for lab,P in (('G1',P1),('G2',P2),('C2-G1',PC1),('C2-G2',PC2)):
    res[lab]=dict(S1lit=S1(P)[0],S1log=S1(P,False)[0],S2=S2(P)[0],S2off=S2(P,0.1)[0])
y1=np.array([g['G1'][2] for g in gal]); y2=np.array([g['G2'][2] for g in gal]); yc1=np.array([g['C2G1'][2] for g in gal])
kmin=y1.max(); kmax=cy.min()
S3=dict(kmin=kmin,kmax=kmax,sep=kmin<kmax,frac=(y1<kmax).mean(),nsav=int((y1<kmax).sum()),
        kmin_G2=y2.max(),frac_G2=(y2<kmax).mean(),kmin_C2=yc1.max(),frac_C2=(yc1<kmax).mean(),
        argkmin=gal[int(y1.argmax())]['name'],argkmax=cl[int(cy.argmin())]['name']+'@R'+cl[int(cy.argmin())]['R'])
# sigma
gs_=np.array([g['sig'] for g in gal]); cs_=np.array([c['sig'] for c in cl])
SIG=dict(gal_min=gs_.min(),gal_max=gs_.max(),gal_med=np.median(gs_),cl_min=cs_.min(),cl_max=cs_.max(),
         sep=gs_.max()<cs_.min(),gal_argmax=gal[int(gs_.argmax())]['name'])
# output
o=open(os.path.join(OUT,'results_V.txt'),'w')
def pr(*a): print(*a); print(*a,file=o)
pr('CALIBRATION gb/a0, ref, gc*/gD, rel gap, dP closed/quad-1, Eeff(gc*)/a0^2, sqrt(4gD/3a0)')
for c in cal: pr('  %g  %.3f  %.4f  %+.2f%%  %.1e  %.1e  %.3f'%(c[0],c[1],c[2],100*(c[2]/c[1]-1),c[3],c[4],c[5]))
pr('N galaxies',len(gal),' cluster points',len(cl),' galaxies with gb<=0 at one point:',sum(g['nneg']>0 for g in gal))
for lab,r_ in res.items(): pr(lab,r_)
pr('S3',S3)
pr('SIGMA',SIG,' galaxies sigma> min clusters:',int((gs_>=cs_.min()).sum()))
pr('CLUSTERS  name R  gb/a0  pc/a0  y  sigma')
for c in cl: pr('  %-8s %s %.4f %.4f %.3f %.0f'%(c['name'],c['R'],c['gb']/a0,c['pc']/a0,c['y'],c['sig']))
g1=np.array(P1)/a0; g2=np.array(P2)/a0
pr('GAL G1 gb/a0 range %.2e..%.2e  pc/a0 %.2e..%.2e  y %.3f..%.3f med %.3f'%(g1[:,0].min(),g1[:,0].max(),g1[:,1].min(),g1[:,1].max(),y1.min(),y1.max(),np.median(y1)))
pr('GAL G2 gb/a0 range %.2e..%.2e  pc/a0 %.2e..%.2e  y %.3f..%.3f med %.3f'%(g2[:,0].min(),g2[:,0].max(),g2[:,1].min(),g2[:,1].max(),y2.min(),y2.max(),np.median(y2)))
pr('y G1 > 1 :',int((y1>1).sum()),' y G2 > 1:',int((y2>1).sum()),'  y C2G1>1:',int((yc1>1).sum()))
pr('Clusters y<1 :',int((cy<1).sum()))
_,inc=S1(P1); _,incl=S1(P1,False); _,inc2=S2(P1)
pr('S1lit G1 incompatibles:',[g['name'] for g,b in zip(gal,inc) if b][:200])
pr('S1log G1 incompatibles:',[g['name'] for g,b in zip(gal,incl) if b])
pr('S2 G1 incompatibles:',[g['name'] for g,b in zip(gal,inc2) if b])
# Q=3 excluded (info)
q=np.array([g['Q'] for g in gal])<3
pr('Info Q<3 (n=%d): S1lit G1 compat %d ; S1log %d ; S3 frac %.3f'%(q.sum(),int((~inc[q]).sum()),int((~incl[q]).sum()),(y1[q]<kmax).mean()))
o.close()
np.savez(os.path.join(OUT,'points_V.npz'),g1=np.array(P1),g2=np.array(P2),c2=np.array(PC1),cgb=cgb,cpc=cpc,cR=np.array([c['R'] for c in cl]),y1=y1,cy=cy,inc=inc,incl=incl)
# figure
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(8,6.5))
xx=np.logspace(-4,2.3,300); gcs=np.array([gcstar(v*a0) for v in xx])/a0
ax.plot(np.log10(xx),np.log10(gcs),'k-',lw=1.8,label=r'$g_c^*(g_b)$ ($E_{eff}=0$, $\kappa=0$)')
ax.plot(np.log10(xx),np.log10(kmax*gcs),'k--',lw=1,label=r'$k_{max}\,g_c^*$ (S3, k=%.2f)'%kmax)
ax.scatter(np.log10(g2[:,0]),np.log10(g2[:,1]),s=10,c='#9db8d9',marker='.',label='SPARC G2 (y max)')
ax.scatter(np.log10(g1[~inc,0]),np.log10(g1[~inc,1]),s=14,c='#2a6fb0',label='SPARC G1 (R_last)')
ax.scatter(np.log10(g1[inc,0]),np.log10(g1[inc,1]),s=22,facecolors='none',edgecolors='#d08a00',label='G1 incompatible S1 (text)')
ax.scatter(np.log10(g1[incl,0]),np.log10(g1[incl,1]),s=40,marker='x',c='#c0392b',label='G1 incompatible S1 (logic)')
m5=np.array([c['R']=='500' for c in cl])
ax.scatter(np.log10(cgb[m5]/a0),np.log10(cpc[m5]/a0),marker='s',s=40,c='#7b3fa0',label='X-COP R500')
ax.scatter(np.log10(cgb[~m5]/a0),np.log10(cpc[~m5]/a0),marker='^',s=40,c='#2e8b57',label='X-COP R200')
ax.set_xlabel(r'$\log_{10}(g_b/a_0)$'); ax.set_ylabel(r'$\log_{10}(p_c/a_0)$')
ax.set_title(r'807-V : $(g_b,p_c)$ plane, $\kappa=0$, enclosed-mass convention'); ax.legend(fontsize=7.5,loc='upper left'); ax.grid(alpha=.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'plane_gb_pc_807V.png'),dpi=140)
