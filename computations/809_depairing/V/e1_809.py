# 809-V step 1 (criterion E1). Independent derivation. Conventions of 807-V (map807.py) reused.
import numpy as np, glob, os
from scipy.optimize import brentq
SP='data/sparc/'
D7='data/astro/content/07_clusters_groups_xcop/'
OUT=os.path.dirname(os.path.abspath(__file__))
G=6.67430e-11; Msun=1.98892e30; kpc=3.085677581e19; Mpc=1e3*kpc; km=1e3
h=0.674; H0=67.4e3/Mpc; fc=0.84; rhoc=3*H0**2/(8*np.pi*G)
a0_th=1.132e-10
U_rho=Msun/kpc**3; U_Q=U_rho/km**3          # Q in Msun kpc^-3 (km/s)^-3
def mfun(x): return np.log1p(x)-x/(1+x)
def moster(M): x=M/10**11.590; return 2*0.0351/(x**-1.376+x**0.608)
def M200_of(Ms): return 10**brentq(lambda lm: np.log10(moster(10**lm)*10**lm)-np.log10(Ms),6,17,xtol=1e-12)
xm=brentq(lambda x: x*x/(1+x)**2-mfun(x),0.5,10)
# ---------- S : SPARC ----------
mrt={}
for l in open(SP+'SPARC_Lelli2016c.mrt'):
    f=l.split()
    if len(f)==19 and f[1].isdigit(): mrt[f[0]]=float(f[7])*1e9
S=[]
for fn in sorted(glob.glob(SP+'rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.atleast_2d(np.loadtxt(fn,comments='#',usecols=range(6)))
    R=d[-1,0]*kpc; Vg,Vd,Vb=d[-1,3]*km,d[-1,4]*km,d[-1,5]*km
    Vbar2=Vg*abs(Vg)+0.5*Vd*abs(Vd)+0.7*Vb*abs(Vb); gN=Vbar2/R
    M200=M200_of(0.5*mrt[name]); c=10**(0.905-0.101*np.log10(M200*h/1e12))
    R200=(3*M200*Msun/(4*np.pi*200*rhoc))**(1/3); rs=R200/c
    Mc=fc*M200*Msun*mfun(R/rs)/mfun(c)
    sig=np.sqrt(G*M200*Msun*mfun(xm)/mfun(c)/(xm*rs))/np.sqrt(2)
    rho=Mc/(4*np.pi/3*R**3)
    S.append(dict(name=name,R=R/kpc,sig=sig/km,rho=rho/U_rho,Q=rho/sig**3/U_Q,
                  nu=sig**2/(gN*R) if gN>0 else np.nan,gN=gN))
# ---------- F1 : X-COP ----------
F1=[]
L=[l for l in open(D7+'xcop_eckert19.csv') if not l.startswith('#')]; hd=L[0].strip().split(',')
for l in L[1:]:
    v=dict(zip(hd,l.strip().split(',')))
    sig=np.sqrt(G*float(v['MHSE200'])*1e14*Msun/(2*float(v['R200_Mpc'])*Mpc))
    for t,fs in (('500',0.012),('200',0.010)):
        R=float(v['R%s_Mpc'%t])*Mpc; M=float(v['MHSE'+t])*1e14*Msun; Mb=(float(v['fgas'+t])+fs)*M
        rho=(M-Mb)/(4*np.pi/3*R**3); gN=G*Mb/R**2
        F1.append(dict(name=v['name']+'@R'+t,R=R/kpc,sig=sig/km,rho=rho/U_rho,Q=rho/sig**3/U_Q,nu=sig**2/(gN*R)))
# ---------- F2 : groups ----------
F2=[]
L=open(D7+'author_milgrom10_groups.csv').read().strip().split('\n'); hd=L[0].split(',')
for l in L[1:]:
    v=dict(zip(hd,l.split(',')))
    sig=float(v['sigma_obs_kms'])*km; R=float(v['R_proj_kpc'])*kpc
    Ms=10**float(v['log10_Mstar']); Md=10**float(v['log10_Mdyn']); fg=float(v['f_gas'])
    Mb_A=Ms*(1+fg/(1-fg))          # reading A (adopted, formula of the protocol) : f_gas = M_gas/M_b
    Mb_B=Ms+fg*Md                  # reading B (variant) : f_gas = M_gas/M_dyn
    out=dict(name=v['name'],alias=v['alias'],R=R/kpc,sig=sig/km,sMOND=float(v['sigma_MOND_kms']),
             Ms=Ms,Md=Md,fg=fg,MbA=Mb_A,MbB=Mb_B,kvir=Md*Msun*G/(sig**2*R))
    for lab,Mb in (('A',Mb_A),('B',Mb_B)):
        rho=(Md-Mb)*Msun/(4*np.pi/3*R**3)      # (1-f_b,tot) M_dyn
        gN=G*Mb*Msun/R**2
        out['rho'+lab]=rho/U_rho; out['Q'+lab]=rho/sig**3/U_Q; out['nu'+lab]=sig**2/(gN*R)
        for a0n,a0 in (('th',a0_th),('12',1.2e-10)):
            out['sMONDrec_%s_%s'%(lab,a0n)]=(4*G*Mb*Msun*a0/81)**0.25/km
    out['ok']=out['sMOND']<out['sig']
    F2.append(out)
# ---------- E1 ----------
lg=np.log10
def e1(Sv,Fv,sens):
    Sv=np.asarray(Sv); Fv=np.asarray(Fv)
    if sens=='grand':   # frozen for large X : soft if X < threshold ; optimal threshold = min F
        gap=lg(Fv.min())-lg(Sv.max()); nok=int((Sv<Fv.min()).sum()); nok_m=int((lg(Sv)<=lg(Fv.min())-0.05).sum())
    else:               # frozen for small X
        gap=lg(Sv.min())-lg(Fv.max()); nok=int((Sv>Fv.max()).sum()); nok_m=int((lg(Sv)>=lg(Fv.max())+0.05).sum())
    return dict(Smin=Sv.min(),Smax=Sv.max(),Fmin=Fv.min(),Fmax=Fv.max(),gap_dex=gap,disj=gap>=0.05,Nok=nok,Nok_marge=nok_m,passes=nok>=158)
F2ok=[g for g in F2 if g['ok']]
sS=[s['sig'] for s in S]; qS=[s['Q'] for s in S]
res={}
for lab,F1sel in (('F1(R500+R200)',F1),('F1 R500 only',[f for f in F1 if f['name'].endswith('500')]),('F1 R200 only',[f for f in F1 if f['name'].endswith('200')])):
    for glab,F2sel,key in (('F2 reading A',F2ok,'QA'),('F2 reading B',F2ok,'QB'),('F2 without exclusion, A',F2,'QA')):
        res[(lab,glab,'sigma')]=e1(sS,[f['sig'] for f in F1sel]+[g['sig'] for g in F2sel],'grand')
        res[(lab,glab,'Q')]=e1(qS,[f['Q'] for f in F1sel]+[g[key] for g in F2sel],'petit')
# informative : S vs F1 alone, S vs F2 alone
info={}
info['sigma S vs F1']=e1(sS,[f['sig'] for f in F1],'grand'); info['Q S vs F1']=e1(qS,[f['Q'] for f in F1],'petit')
info['sigma S vs F2']=e1(sS,[g['sig'] for g in F2ok],'grand'); info['Q S vs F2(A)']=e1(qS,[g['QA'] for g in F2ok],'petit')
# ---------- output ----------
o=open(os.path.join(OUT,'results_V_809.txt'),'w')
def pr(*a): print(*a); print(*a,file=o)
pr('N_S=%d  N_F1=%d points  N_F2=%d (of which %d with sigma_MOND<sigma_obs)'%(len(S),len(F1),len(F2),len(F2ok)))
pr('xm (Vmax NFW) = %.5f'%xm)
pr('\nGROUPS : name alias R sig_obs sig_MOND ok | Mstar Mdyn fgas | MbA MbB | kvir=G Mdyn/(sig^2 R) | QA QB | nuA nuB | sigMOND recomputed A(a0th,1.2) B(a0th,1.2)')
for g in F2:
    pr('  %-9s %-12s %4.0f %4.0f %4.0f %-5s| %.2e %.2e %.3f | %.2e %.2e | %.2f | %.3e %.3e | %.2f %.2f | %.0f %.0f %.0f %.0f'%(g['name'],g['alias'],g['R'],g['sig'],g['sMOND'],g['ok'],g['Ms'],g['Md'],g['fg'],g['MbA'],g['MbB'],g['kvir'],g['QA'],g['QB'],g['nuA'],g['nuB'],g['sMONDrec_A_th'],g['sMONDrec_A_12'],g['sMONDrec_B_th'],g['sMONDrec_B_12']))
pr('\nCLUSTERS : name R_kpc sigma rho Q nu')
for f in F1: pr('  %-12s %6.0f %6.0f %.3e %.3e %.2f'%(f['name'],f['R'],f['sig'],f['rho'],f['Q'],f['nu']))
sa=np.array(sS); qa=np.array(qS); na=np.array([s['nu'] for s in S])
pr('\nSPARC : sigma min/med/max %.1f %.1f %.1f ; Q min/med/max %.3e %.3e %.3e ; nu min/med/max(nan excluded) %.2f %.2f %.2f ; nu nan: %s'%(sa.min(),np.median(sa),sa.max(),qa.min(),np.median(qa),qa.max(),np.nanmin(na),np.nanmedian(na),np.nanmax(na),[s['name'] for s in S if np.isnan(s['nu'])]))
pr('SPARC sigma >= 195 :',sorted([(s['name'],round(s['sig'])) for s in S if s['sig']>=195],key=lambda t:-t[1]))
pr('\nE1 (Q in Msun kpc^-3 (km/s)^-3)')
for k,r in res.items(): pr('  %-15s %-22s %-6s S[%.3g,%.3g] F[%.3g,%.3g] gap %+.3f dex disj(0.05)=%s  N_S,ok=%d (with margin %d)  pass=%s'%(k[0],k[1],k[2],r['Smin'],r['Smax'],r['Fmin'],r['Fmax'],r['gap_dex'],r['disj'],r['Nok'],r['Nok_marge'],r['passes']))
pr('\nINFO pairs')
for k,r in info.items(): pr('  %-15s S[%.3g,%.3g] F[%.3g,%.3g] gap %+.3f dex N_S,ok=%d'%(k,r['Smin'],r['Smax'],r['Fmin'],r['Fmax'],r['gap_dex'],r['Nok']))
# Q : galaxies on the wrong side
qF=max([f['Q'] for f in F1]+[g['QA'] for g in F2ok])
pr('SPARC with Q <= max F (A):',len([s for s in S if s['Q']<=qF]))
nuF=[f['nu'] for f in F1]+[g['nuA'] for g in F2ok]
pr('nu F1 %.2f..%.2f ; F2(A) %.2f..%.2f'%(min(nuF[:24]),max(nuF[:24]),min(nuF[24:]),max(nuF[24:])))
o.close()
np.savez(os.path.join(OUT,'values_V_809.npz'),S_name=[s['name'] for s in S],S_sig=sa,S_Q=qa,S_nu=na,
  F1_name=[f['name'] for f in F1],F1_sig=[f['sig'] for f in F1],F1_Q=[f['Q'] for f in F1],F1_nu=[f['nu'] for f in F1],
  F2_name=[g['name'] for g in F2],F2_sig=[g['sig'] for g in F2],F2_QA=[g['QA'] for g in F2],F2_QB=[g['QB'] for g in F2],F2_ok=[g['ok'] for g in F2],F2_nuA=[g['nuA'] for g in F2])
# ---------- figure ----------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rng=np.random.default_rng(0)
fig,axs=plt.subplots(1,2,figsize=(11,5.2))
pops=[('S : SPARC (R_last)',sa,qa,'#2a6fb0','o'),
      ('F1 : X-COP R500',np.array([f['sig'] for f in F1 if f['name'].endswith('500')]),np.array([f['Q'] for f in F1 if f['name'].endswith('500')]),'#7b3fa0','s'),
      ('F1 : X-COP R200',np.array([f['sig'] for f in F1 if f['name'].endswith('200')]),np.array([f['Q'] for f in F1 if f['name'].endswith('200')]),'#2e8b57','^'),
      ('F2 : groups (reading A)',np.array([g['sig'] for g in F2ok]),np.array([g['QA'] for g in F2ok]),'#d08a00','D')]
ex=[g for g in F2 if not g['ok']]
for ax,j,yl,lab in ((axs[0],1,r'$\log_{10}\sigma$ [km/s]','sigma'),(axs[1],2,r'$\log_{10}Q$ [M$_\odot$ kpc$^{-3}$ (km/s)$^{-3}$]','Q')):
    for i,p in enumerate(pops):
        y=np.log10(p[j]); ax.scatter(i+rng.uniform(-.18,.18,len(y)),y,s=12 if i==0 else 30,c=p[3],marker=p[4],alpha=.75)
    if ex:
        y=np.log10([g['sig'] if j==1 else g['QA'] for g in ex]); ax.scatter([3]*len(y),y,s=60,facecolors='none',edgecolors='r',marker='D',label='excluded group (σ_MOND ≥ σ_obs)')
    Fv=np.concatenate([pops[1][j],pops[2][j],pops[3][j]])
    thr=np.log10(Fv.min() if j==1 else Fv.max()); ax.axhline(thr,c='k',ls='--',lw=1,label='best threshold keeping all F frozen')
    r=res[('F1(R500+R200)','F2 reading A','sigma' if j==1 else 'Q')]
    ax.set_title('%s : N_S,ok = %d/175, gap %+.2f dex'%(lab,r['Nok'],r['gap_dex']),fontsize=10)
    ax.set_xticks(range(4)); ax.set_xticklabels([p[0] for p in pops],rotation=15,fontsize=8); ax.set_ylabel(yl); ax.grid(alpha=.3); ax.legend(fontsize=7.5)
fig.suptitle('809-V, step 1 (E1) : σ and Q = ρ̄_c(<R)/σ³ per population',fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(OUT,'E1_sigma_Q_809V.png'),dpi=140)
