# V independant de 879 : SHMR de Kravtsov tabulee puis inversee par interpolation, contraction de Blumenthal par iteration de point fixe,
# loi par la forme fermee g = gN/2 + sqrt(gN^2/4 + gN*a0*...) NON : on resout g_N = 2B(y - D(y)) par bissection maison.
import numpy as np, os
G=4.30091e-6; a0=1.132e-10*3.0857e19/1e6; B=6*a0; fc=0.84; h=0.674; rhoc=127.0
def D(y): return y*(np.sqrt(1+9*y*y)-3*y)
def glaw(gN):
    lo,hi=0.0,1e6
    for _ in range(200):
        mid=0.5*(lo+hi)
        if 2*B*(mid-D(mid))<gN: lo=mid
        else: hi=mid
    y=0.5*(lo+hi); return B*(2*y-D(y))
def fK(x): return -np.log10(10**(-1.750*x)+1)+4.290*(np.log10(1+np.exp(min(x,50))))**0.595/(1+np.exp(10**(-x)))
lh=np.linspace(9.5,15.0,2000); lms=np.array([-1.663+11.43+fK(l-11.43)-fK(0.0) for l in lh])
Mh_of=lambda Mb: 10**np.interp(np.log10(Mb),lms,lh)
def mfun(x): return np.log(1+x)-x/(1+x)
cnt=[0,0,0]; worst=[]
for line in open('donnees/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:]:
    t=line.split()
    if len(t)<18: continue
    p=f'donnees/sparc/rotmod/{t[0]}_rotmod.dat'
    if not os.path.exists(p): continue
    a=np.atleast_2d(np.loadtxt(p,comments='#')); R=a[:,0]
    V2=np.maximum(a[:,3]*np.abs(a[:,3])+0.5*a[:,4]**2+0.7*a[:,5]**2,1e-6); Mb=V2*R/G
    Mbar=0.5*float(t[7])*1e9+1.33*float(t[13])*1e9; M2=Mh_of(Mbar)
    R2=(3*M2/(4*np.pi*200*rhoc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12)); rs=R2/c
    MN=lambda r: M2*mfun(r/rs)/mfun(c)
    dv=0.0
    for i,rf in enumerate(R):
        ri=rf
        for _ in range(200):  # point fixe : ri = rf (Mb + fc MN(ri)) / MN(ri)
            new=rf*(Mb[i]+fc*MN(ri))/MN(ri); ri=0.5*ri+0.5*new
        Mreal=Mb[i]+fc*MN(ri); Mlaw=glaw(V2[i]/R[i])*R[i]**2/G
        if Mlaw>Mreal: dv=max(dv,1-np.sqrt(Mreal/Mlaw))
    cnt[0]+=1; cnt[1]+=dv<=0.05; cnt[2]+=dv<=0.10; worst.append((round(dv,3),t[0]))
worst.sort(reverse=True)
print(f"V : N={cnt[0]} ; <=5 % : {cnt[1]} ; <=10 % : {cnt[2]} ; pires {worst[:6]}")
