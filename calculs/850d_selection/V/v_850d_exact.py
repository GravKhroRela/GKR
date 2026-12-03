# Dossier 850d -- V2 : energies exactes du dossier 758 (f0 fige, f1 souple) + ressort F2. Independant de E.
import math
exec(open('v_850d.py').read().split("for lM in")[0])
def U_of(P):            # U(P) = int_0^P g(p) dp, p = B D(y)/(4 pi G), g = B(2y - D(y)) ; integration en y
    # trouver y tel que B D(y)/(4piG) = P (D croissante de 0 a 1/6)
    t=4*math.pi*G*P/B
    if t>=1/6: t=1/6-1e-12
    lo,hi=0.0,1.0
    while D(hi)<t: hi*=2
    for _ in range(200):
        m=0.5*(lo+hi)
        if D(m)<t: lo=m
        else: hi=m
    Y=0.5*(lo+hi); n=400; s=0.0
    for i in range(n):
        y=(i+0.5)*Y/n; dy=Y/n; Dp=(D(y+1e-7)-D(y-1e-7))/2e-7
        s+=B*(2*y-D(y))*B*Dp/(4*math.pi*G)*dy
    return s
for lM in (10,11,12,13):
    M=10**lM*MS; R2=(3*M/(4*math.pi*200*rhoc))**(1/3)
    c=10**(0.905-0.101*math.log10(10**lM*h/1e12)); rs=R2/c; rhos=M/(4*math.pi*rs**3*mfun(c))
    rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mfun(r/rs)/mfun(c)
    def sig2(r, n=300):
        a,b=math.log(r),math.log(300*R2); s=0.0
        for i in range(n):
            x=math.exp(a+(i+0.5)*(b-a)/n); s+=rho(x)*G*Mr(x)/x**2*x*(b-a)/n
        return s/rho(r)
    Mb=0.2*0.156*M; Rsp=1.83*R2; W0p=1.6565e-3/(16*math.pi)*Apol
    tot=n0=nk=nF2=nF2w=0.0; samples=[]
    for k in range(40):
        r=Rsp*10**(-1.7+1.7*(k+0.5)/40); s2=sig2(r); w=r**3; tot+=w
        gN=G*Mb/r**2; g,y=law(gN); Peq=(g-gN)/(4*math.pi*G); Pc=G*fc*Mr(r)/r**2/(4*math.pi*G)
        f1=U_of(Peq)-gN*Peq-2*math.pi*G*Peq**2; f0=-gN*Pc-2*math.pi*G*Pc**2
        d=f1-f0; kc=1.5*fc*rho(r)*s2; spring=1.5*kap*fc*rho(r)*s2
        n0+=w*(d<0); nk+=w*(d-kc<0); nF2+=w*(d-spring<0); nF2w+=w*(d-spring+W0p<0)
        if k in (8,24,36): samples.append(f'r={r/Rsp:.2f}: f1-f0={d:.1e} ress={spring:.1e}')
    print(f'1e{lM} : souple prefere (volume dans R_sp) : sans terme {n0/tot:.0%} ; avec k_c (758) {nk/tot:.0%} ; ressort F2 {nF2/tot:.0%} ; F2 + W0p {nF2w/tot:.0%} | '+' | '.join(samples))
