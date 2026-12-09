"""Dossier 1099 - independent verifier V. Stripping of satellite charge halos by collisions.
Units: SI internally; print in astro units. Data read as data only."""
import numpy as np, csv
G=6.67430e-11; hbar=1.054571817e-34; c=2.99792458e8; eV=1.602176634e-19
kpc=3.0856775814913673e19; pc=kpc/1e3; Msun=1.98847e30; Gyr=3.15576e16; kms=1e3
a0=1.132e-10
kappa=0.1*kpc**2
# ---- cross section ----
def sigma_over_m(m_eV, lam=1.0):
    m=m_eV*eV/c**2
    a=G*kappa*lam**3*m**3/hbar**2
    return 8*np.pi*a**2/m, a
s1,a1=sigma_over_m(1.0)
print("sigma/m(1eV) = %.4e cm^2/g ; a(1eV)=%.3e m"%(s1*1e4/1e3, a1))   # m^2/kg -> cm^2/g : *10
masses=[4e-3,1e-2,0.1,1.0,1.8]
for mm in masses:
    s,a=sigma_over_m(mm); m=mm*eV/c**2; k=m*300e3/hbar
    print("m=%g eV: sigma/m=%.3e cm^2/g, k a (V=300)=%.1e"%(mm,s*10,k*a))
# ---- data ----
rows=[]
with open('/home/claude/depot_gkr/data/astro/dsph_847.csv') as f:
    for line in f:
        if line.startswith('#'): continue
        rows.append(line)
rd=list(csv.DictReader(rows))
alpha=2.0
Vcs=[150,200,250]
res={}
print("\nname  rh(pc) r12(pc) sig  rp  ra  M12(Msun) Ms12  ")
for d in rd:
    rh=float(d['rh_sph'])*pc; r12=4/3*rh; sig=float(d['sig'])*kms
    Vs2=3*sig**2; M12=Vs2*r12/G; Ms=10**float(d['logMs'])*Msun
    # Plummer: projected half-light R = a ; 3D half-mass = 1.305 a
    Ms12=Ms*r12**3/(r12**2+rh**2)**1.5
    d.update(dict(rh=rh,r12=r12,Vs2=Vs2,M12=M12,Ms=Ms,Ms12=Ms12,rp=float(d['rperi'])*kpc,ra=float(d['rapo'])*kpc))
    print("%-9s %5.0f %5.0f %5.2f %5.1f %5.1f %.2e %.2e  M*/Mdyn(<r12)=%.3f"%(d['nom'],rh/pc,r12/pc,sig/kms,d['rp']/kpc,d['ra']/kpc,M12/Msun,Ms12/Msun,Ms12/M12))
def Vperi(Vc,rp,ra):
    return Vc*np.sqrt(2*np.log(ra/rp)/(1-(rp/ra)**2))
def rho_iso(Vc,r): return Vc**2/(4*np.pi*G*r**2)
# orbit in isothermal host: radial period and orbit average of rho*V and rho*V^3
def orbit(Vc,rp,ra,n=20000):
    E_L = None
    Vp=Vperi(Vc,rp,ra); L=rp*Vp; E=0.5*Vp**2+Vc**2*np.log(rp)
    # r = rp..ra param: r = rp + (ra-rp)(1-cos u)/2
    u=np.linspace(0,np.pi,n+1); u=0.5*(u[1:]+u[:-1])
    r=rp+(ra-rp)*(1-np.cos(u))/2; drdu=(ra-rp)*np.sin(u)/2
    vr2=2*(E-Vc**2*np.log(r))-L**2/r**2; vr2=np.maximum(vr2,1e-30)
    dt=drdu/np.sqrt(vr2)*(np.pi/n)
    V=np.sqrt(2*(E-Vc**2*np.log(r)))
    T=2*dt.sum(); rho=rho_iso(Vc,r)
    path=2*(V*dt).sum()
    return dict(T=T,Vp=Vp,mean_rhoV=2*(rho*V*dt).sum()/T,mean_rhoV3=2*(rho*V**3*dt).sum()/T,
                path=path,int_rhoV=2*(rho*V*dt).sum(),int_rhoV3=2*(rho*V**3*dt).sum(),
                tnear=2*dt[r<2*rp].sum(), int_rhoVsq_dt=None)
out=[]
for d in rd:
    for Vc in Vcs:
        Vc_=Vc*kms; o=orbit(Vc_,d['rp'],d['ra']); Vp=o['Vp']
        rhoh=rho_iso(Vc_,d['rp'])
        cs=np.sqrt(4*np.pi*G*kappa*rhoh)
        # Q2 isothermal ram pressure
        rdiso=d['Vs2']*np.sqrt(alpha/(4*np.pi*G*rhoh*Vp**2))
        # alt (support): restoring per unit mass = baryonic field only: alpha*rho_s(r)*G M*(<r)/r
        # rho_s isothermal (charge); solve rho_h Vp^2 = alpha*rho_s(r)*G*Ms(<r)/r
        rr=np.logspace(np.log10(d['rh']*0.001),np.log10(d['rh']*50),4000)
        rho_s=d['Vs2']/(4*np.pi*G*rr**2)
        Msr=d['Ms']*rr**3/(rr**2+d['rh']**2)**1.5
        lhs=alpha*rho_s*G*Msr/rr
        idx=np.where(lhs>=rhoh*Vp**2)[0]; rdb=rr[idx[-1]] if len(idx) else 0.0
        # non-collisional separation: baryon field of satellite vs host field at rp
        gb=G*Msr/rr**2; ghost=Vc_**2/d['rp']
        idx2=np.where(gb>=ghost)[0]; rsep=rr[idx2[-1]] if len(idx2) else 0.0
        # NFW sensitivity: normalise to M12, rs = r12 and 2*r12
        rdn={}
        for f in (0.5,1.0,2.0):
            rs=f*d['r12']; mu=lambda x: np.log(1+x)-x/(1+x)
            rho0=d['M12']/(4*np.pi*rs**3*mu(d['r12']/rs))
            rhon=rho0/((rr/rs)*(1+rr/rs)**2); Mn=4*np.pi*rho0*rs**3*mu(rr/rs)
            l=alpha*rhon*G*Mn/rr; ii=np.where(l>=rhoh*Vp**2)[0]
            rdn[f]=rr[ii[-1]] if len(ii) else 0.0
        # Q1
        tau={}; lh={}; P={}
        for mm in masses:
            sm,_=sigma_over_m(mm)
            tau[mm]=sm*d['Vs2']/(4*G*d['r12'])   # chord at b=r12 through r^-2 profile
            lh[mm]=1/(rhoh*sm); P[mm]=o['int_rhoV']*sm  # = int rho_h sm V dt over one orbit (= L_orb/l_h)
        # Q3 KH: Mdot = pi r^2 rho_h V, r = min(rd, r12)
        rK=min(rdiso,d['r12'])
        tKH_peri=d['M12']/(np.pi*rK**2*rhoh*Vp)
        Mdot_avg=np.pi*rK**2*o['mean_rhoV']
        tKH_proto_peri=d['M12']/(np.pi*rdiso**2*rhoh*Vp)/Gyr; tKH_proto_avg=d['M12']/(np.pi*rdiso**2*o['mean_rhoV'])/Gyr
        gbmax=(G*d['Ms']*rr/(rr**2+d['rh']**2)**1.5).max(); gh=Vc_**2/d['rp']
        tKH_avg=d['M12']/Mdot_avg
        # alt KH with baryonic restoring radius
        rKb=max(min(rdb,d['r12']),1e-9*kpc)
        tKH_avg_b=d['M12']/(np.pi*rKb**2*o['mean_rhoV'])
        # Q4 energy per orbit through r12 cross section vs binding
        Eorb=np.pi*d['r12']**2*0.5*o['int_rhoV3']
        Ebind=d['M12']*d['Vs2']; Ebind_b=d['M12']*G*d['Ms12']/d['r12']
        out.append(dict(nom=d['nom'],Vc=Vc,Vp=Vp/kms,rhoh=rhoh/(Msun/pc**3),cs=cs/kms,rdiso=rdiso/pc,r12=d['r12']/pc,
            rdb=rdb/pc,rsep=rsep/pc,rdn=rdn,tau=tau,lh=lh,P=P,tKH_peri=tKH_peri/Gyr,tKH_avg=tKH_avg/Gyr,
            tKH_avg_b=tKH_avg_b/Gyr,T=o['T']/Gyr,tnear=o['tnear']/Gyr,E=Eorb/Ebind,Eb=Eorb/Ebind_b,
            tp=tKH_proto_peri,ta=tKH_proto_avg,gbg=gbmax/gh,tsep=np.sqrt(2*d['rh']/gh)/Gyr*1e3,Mfrac=min(rdiso/d['r12'],1.0)))
print("\nQ0/Q2/Q3/Q4 per satellite and Vc")
print("name      Vc  Vp   rho_h(Msun/pc3) cs(km/s) V/cs  r_d  r12  rd/r12  rd_NFW(0.5,1,2)/r12   rd_bar  r_sep  tKHperi tKHavg  T_orb  E/Ebind  E/Ebind_bar")
for o in out:
    print("%-9s %3d %4.0f %.2e %6.3f %6.0f %5.0f %5.0f %5.2f  %4.2f %4.2f %4.2f  %5.1f %5.1f  %6.2f %6.2f %5.2f %6.3f %8.2e"%(
      o['nom'],o['Vc'],o['Vp'],o['rhoh'],o['cs'],o['Vp']/o['cs'],o['rdiso'],o['r12'],o['rdiso']/o['r12'],
      o['rdn'][0.5]/pc/o['r12'],o['rdn'][1.0]/pc/o['r12'],o['rdn'][2.0]/pc/o['r12'],o['rdb'],o['rsep'],o['tKH_peri'],o['tKH_avg'],o['T'],o['E'],o['Eb']))
print("\nQ1 tau(r12) and P per orbit, Vc=200")
for o in out:
    if o['Vc']!=200: continue
    print(o['nom'], " ".join("m=%g: tau=%.1e l_h=%.1e pc P=%.1e |"%(mm,o['tau'][mm],o['lh'][mm]/pc,o['P'][mm]) for mm in (4e-3,1.8)))
print("\nalt KH (baryonic restoring) tKH_avg Gyr:")
for o in out: print(o['nom'],o['Vc'],"%.2e"%o['tKH_avg_b'])
# summary counts
for Vc in Vcs:
    sel=[o for o in out if o['Vc']==Vc]
    print("Vc=%d: rd>=r12: %d/8 ; rd<r12/2: %d/8 ; min tKH_avg=%.1f Gyr; min tKH_peri=%.2f; NFW(rs=r12) rd>=r12: %d/8; rd_bar>=r12: %d/8"%(Vc,
      sum(o['rdiso']>=o['r12'] for o in sel),sum(o['rdiso']<o['r12']/2 for o in sel),min(o['tKH_avg'] for o in sel),min(o['tKH_peri'] for o in sel),
      sum(o['rdn'][1.0]/pc>=o['r12'] for o in sel),sum(o['rdb']>=o['r12'] for o in sel)))

print("\nprotocol KH (pi r_d^2): t_peri, t_avg (Gyr); time r<2rp per orbit; max g_b,sat / g_host(rp); t to drift r_h (Myr)")
for o in out: print("%-9s %3d %6.2f %6.2f %5.2f  %.3f  %4.0f"%(o['nom'],o['Vc'],o['tp'],o['ta'],o['tnear'],o['gbg'],o['tsep']))
import collections
for Vc in Vcs:
    sel=[o for o in out if o['Vc']==Vc]
    print(Vc,"min ta=%.2f max ta=%.2f n(ta<10)=%d n(ta<1)=%d ; NFW rd/r12 min (rs=.5,1,2): %s"%(min(o['ta'] for o in sel),max(o['ta'] for o in sel),sum(o['ta']<10 for o in sel),sum(o['ta']<1 for o in sel),
      [round(min(o['rdn'][f]/pc/o['r12'] for o in sel),2) for f in (0.5,1,2)]))
