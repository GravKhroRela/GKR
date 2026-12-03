# Dossier 850d/e -- V : bords F2 (selection exacte 758, ressort, W0p, paroi) pour les tranches KiDS, independant de E.
import math
exec(open("v_850d_exact.py").read().split("\nfor lM in")[0])
Ups=5.96e5; W0p=1.6565e-3/(16*math.pi)*Apol; ZL=0.22
rhocz=rhoc*(0.315*(1+ZL)**3+0.685)
for lMs,lM200 in ((9.4,11.18),(10.45,11.88),(10.7,12.30),(10.9,12.78)):
    M=10**lM200*MS; R2=(3*M/(4*math.pi*200*rhocz))**(1/3)
    c=10**(0.905-0.101*math.log10(10**lM200*h/1e12)); rs=R2/c; rhos=M/(4*math.pi*rs**3*mfun(c))
    rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mfun(r/rs)/mfun(c)
    def rs2(r, n=300):
        a,b=math.log(r),math.log(300*R2); s=0.0
        for i in range(n):
            x=math.exp(a+(i+0.5)*(b-a)/n); s+=rho(x)*G*Mr(x)/x**2*x*(b-a)/n
        return s
    Mb=1.3*10**lMs*MS; Rsp=1.83*R2; edge=None
    for k in range(120):
        r=R2*10**(-1.5+2.0*k/120)
        gN=G*Mb/r**2; g,y=law(gN); Peq=(g-gN)/(4*math.pi*G); Pc=G*fc*Mr(r)/r**2/(4*math.pi*G)
        d=U_of(Peq)-gN*Peq-2*math.pi*G*Peq**2-(-gN*Pc-2*math.pi*G*Pc**2)
        spring=1.5*kap*fc*rs2(r) if r<Rsp else 0.0
        if -d+spring-W0p-2*Ups/r<=0: edge=r; break
    print(f'log M* = {lMs} : R200 = {R2/KPC:.0f} kpc ; bord = {edge/KPC:.0f} kpc')
