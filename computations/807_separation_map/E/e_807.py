exec(open('lib.py').read())
import glob, os, json
fcd=0.84; h=0.674; H0=67.4
meta={}
for line in open('data/sparc/SPARC_Lelli2016c.mrt',encoding='latin-1'):
    f=line.split()
    if len(f)>=19 and f[1].isdigit() and f[17].isdigit(): meta[f[0]]=(float(f[7]),int(f[17]))
def M200_of(Ms_):
    f=lambda lM: np.log10(2*0.0351/((10**(lM-11.590))**-1.376+(10**(lM-11.590))**0.608)*10**lM)-np.log10(Ms_)
    return 10**brentq(f,6,16)
def nfw(M200):
    H=H0*1e3/(1e3*kpc); rc=3*H**2/(8*np.pi*G)
    c=10**(0.905-0.101*np.log10(M200*h/1e12)); R2=(3*M200*Ms/(4*np.pi*200*rc))**(1/3); rs=R2/c; mc=np.log(1+c)-c/(1+c)
    rho_s=M200*Ms/(4*np.pi*rs**3*mc)
    Mof=lambda x: M200*Ms*(np.log(1+x/rs)-(x/rs)/(1+x/rs))/mc
    rho=lambda x: rho_s/((x/rs)*(1+x/rs)**2)
    vmax=np.sqrt(G*Mof(2.163*rs)/(2.163*rs))
    return rho,Mof,R2,vmax
gcs_cache={}
def gcs(gb):
    k=round(np.log10(gb),3)
    if k not in gcs_cache: gcs_cache[k]=float(gcstar(10**k))
    return gcs_cache[k]
gal=[]
for fn in sorted(glob.glob('data/sparc/rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.loadtxt(fn); r=d[:,0]*kpc
    Vb2=np.maximum(np.abs(d[:,3])*d[:,3]+0.5*np.abs(d[:,4])*d[:,4]+0.7*np.abs(d[:,5])*d[:,5],0)*1e6
    gb=Vb2/r/a0
    rho,Mof,R2,vmax=nfw(M200_of(0.5*meta[name][0]*1e9))
    pc=np.array([fcd*G*Mof(x)/x**2/a0 for x in r])
    pc2=np.array([(4*np.pi/3)*G*fcd*rho(x)*x/a0 for x in r])
    ok=gb>0
    y=np.full(len(r),np.nan); y[ok]=[pc[i]/gcs(gb[i]) for i in np.where(ok)[0]]
    i2=int(np.nanargmax(y))
    gal.append(dict(name=name,Q=meta[name][1],gb1=gb[-1],pc1=pc[-1],y1=y[-1],gb2=gb[i2],pc2=pc[i2],y2=y[i2],
                    pcC2=pc2[-1],yC2=pc2[-1]/gcs(gb[-1]),sig=vmax/np.sqrt(2)/1e3,gD1=glaw(gb[-1])-gb[-1]))
rows=[l.strip().split(',') for l in open('data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv') if not l.startswith('#')]
hdr=rows[0]; X={c:[r[k] for r in rows[1:]] for k,c in enumerate(hdr)}
cl=[]
for j,nm in enumerate(X['name']):
    M200=float(X['MHSE200'][j])*1e14*Ms; R200=float(X['R200_Mpc'][j])*1e3*kpc
    sig=np.sqrt(G*M200/(2*R200))/1e3
    for lab,R_,M_,fg,fs in (("R500",'R500_Mpc','MHSE500','fgas500',0.012),("R200",'R200_Mpc','MHSE200','fgas200',0.010)):
        M=float(X[M_][j])*1e14*Ms; Mb=(float(X[fg][j])+fs)*M; R=float(X[R_][j])*1e3*kpc
        gb=G*Mb/R**2/a0; pc=G*(M-Mb)/R**2/a0
        cl.append(dict(name=nm,lab=lab,gb=gb,pc=pc,y=pc/gcs(gb),sig=sig))
out=[]; P=lambda *a: (print(*a), out.append(' '.join(map(str,a))))
P("Galaxies:",len(gal),"; cluster points:",len(cl))
P("Clusters gb/a0 : %.3g-%.3g ; pc/a0 : %.3g-%.3g ; y : %.2f-%.2f"%(min(c['gb'] for c in cl),max(c['gb'] for c in cl),min(c['pc'] for c in cl),max(c['pc'] for c in cl),min(c['y'] for c in cl),max(c['y'] for c in cl)))
for G_ in ('1','2'):
    gbs=np.array([g['gb'+G_] for g in gal]); pcs=np.array([g['pc'+G_] for g in gal])
    P("G%s gal gb/a0 : %.3g-%.3g (med %.3g) ; pc/a0 : %.3g-%.3g ; y med %.2f"%(G_,gbs.min(),gbs.max(),np.median(gbs),pcs.min(),pcs.max(),np.median([g['y'+G_] for g in gal])))
    inc=[any(g['gb'+G_]>=c['gb'] and g['pc'+G_]>=c['pc'] for c in cl) for g in gal]
    P("S1 G%s : N_sep = %d / 175"%(G_,175-sum(inc)))
# S2
bins=lambda x: int(np.floor(np.log10(x)/0.2))
inc2=[any(bins(c['gb'])==bins(g['gb1']) and c['pc']<=g['pc1'] for c in cl) for g in gal]
P("S2 G1 : N_sep2 = %d / 175 ; galaxies in a bin containing a cluster : %d"%(175-sum(inc2),sum(any(bins(c['gb'])==bins(g['gb1']) for c in cl) for g in gal)))
kmin=max(g['y1'] for g in gal); kmax=min(c['y'] for c in cl)
P("S3 : k_min (gal) = %.3f ; k_max (clusters) = %.3f ; separable: %s ; galaxies saved at k=k_max : %d/175"%(kmin,kmax,kmin<kmax,sum(g['y1']<kmax for g in gal)))
inc3=[any(g['gb1']>=c['gb'] and g['pcC2']>=c['pc'] for c in cl) for g in gal]
P("C2 S1 : N_sep = %d / 175 ; y med C2 %.2f"%(175-sum(inc3),np.median([g['yC2'] for g in gal])))
P("Already soft (y1<1) : %d/175 ; frozen clusters (y>1) : %d/24"%(sum(g['y1']<1 for g in gal),sum(c['y']>1 for c in cl)))
sg=np.array([g['sig'] for g in gal]); sc=np.array([c['sig'] for c in cl])
P("sigma gal : %.0f-%.0f km/s ; sigma clusters : %.0f-%.0f km/s ; separated: %s"%(sg.min(),sg.max(),sc.min(),sc.max(),sg.max()<sc.min()))
# Q=1 subset
q1=[g for g in gal if g['Q']==1]
incq=[any(g['gb1']>=c['gb'] and g['pc1']>=c['pc'] for c in cl) for g in q1]
P("S1 G1 Q=1 : %d / %d"%(len(q1)-sum(incq),len(q1)))
open('e_output.txt','w').write('\n'.join(out)+'\n')
json.dump(dict(gal=gal,cl=cl),open('e_res.json','w'))
