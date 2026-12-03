# Dossier 852 -- Draco sous F2' : la phase souple est-elle preferee (energies exactes 758 + ressort + W0p) ?
import math
exec(open("v_850d_exact.py").read().split("\nfor lM in")[0])
W0p=1.6565e-3/(16*math.pi)*Apol
for nom,lM,Mb in (('Draco',math.log10(1.8e9),6.0e5),('Ursa Minor',math.log10(2.8e9),6.0e5),('Fornax',math.log10(2.19e10),3.9e7)):
    M=10**lM*MS; R2=(3*M/(4*math.pi*200*rhoc))**(1/3)
    c=10**(0.905-0.101*math.log10(10**lM*h/1e12)); rs=R2/c; rhos=M/(4*math.pi*rs**3*mfun(c))
    rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mfun(r/rs)/mfun(c)
    def rs2(r, n=300):
        a,b=math.log(r),math.log(300*R2); s=0.0
        for i in range(n):
            x=math.exp(a+(i+0.5)*(b-a)/n); s+=rho(x)*G*Mr(x)/x**2*x*(b-a)/n
        return s
    out=[]
    for rpc in (50,150,300,1000):
        r=rpc*3.0857e16; gN=G*Mb*MS/r**2; g,y=law(gN); Peq=(g-gN)/(4*math.pi*G); Pc=G*fc*Mr(r)/r**2/(4*math.pi*G)
        sel=U_of(Peq)-gN*Peq-2*math.pi*G*Peq**2-(-gN*Pc-2*math.pi*G*Pc**2); spring=1.5*kap*fc*rs2(r)
        out.append(f'{rpc} pc: x=g_c/g_D={G*fc*Mr(r)/r**2/(g-gN):.1f} sel={sel:.1e} ressort={spring:.1e} -> {"SOUPLE" if spring-sel-W0p>0 else "fige"}')
    print(nom+' : '+' | '.join(out))
