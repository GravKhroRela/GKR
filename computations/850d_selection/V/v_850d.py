# Study 850d -- V (independent of E). python3 -I -B v_850d.py > v_850d_output.txt
import math
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; A0=1.132e-10; B=6*A0; Apol=B*B/(2*math.pi*G)
h=0.674; H0=67.4e3/(1e3*KPC); rhoc=3*H0**2/(8*math.pi*G); fc=0.84; kap=10.0
def D(y): return y*(math.sqrt(1+9*y*y)-3*y)
def G2(y): return y**3-((1+9*y*y)**1.5-1)/27
def law(gN):            # parametric g(y) and gN(y) : bisection on y
    lo,hi=0.0,1.0
    while 2*B*(hi-D(hi))<gN: hi*=2
    for _ in range(200):
        m=0.5*(lo+hi)
        if 2*B*(m-D(m))<gN: lo=m
        else: hi=m
    y=0.5*(lo+hi); return B*(2*y-D(y)), y
def xstar(gN):          # table of the treatise, interpolation in log g_N
    T=[(0.01,0.28),(0.1,0.43),(1,0.61),(10,0.85)]; t=math.log10(max(min(gN/A0,10),0.01))
    for (a,ra),(b,rb) in zip(T,T[1:]):
        if t<=math.log10(b): return ra+(rb-ra)*(t-math.log10(a))/(math.log10(b)-math.log10(a))
    return 0.85
def mfun(x): return math.log(1+x)-x/(1+x)
for lM in (10,11,12,13):
    M=10**lM*MS; R2=(3*M/(4*math.pi*200*rhoc))**(1/3)
    c=10**(0.905-0.101*math.log10(10**lM*h/1e12)); rs=R2/c; rhos=M/(4*math.pi*rs**3*mfun(c))
    rho=lambda r: rhos/((r/rs)*(1+r/rs)**2); Mr=lambda r: M*mfun(r/rs)/mfun(c)
    def sig2(r, n=400):  # exact isotropic Jeans, quadrature in log
        a,b=math.log(r),math.log(300*R2); s=0.0
        for i in range(n):
            x=math.exp(a+(i+0.5)*(b-a)/n); s+=rho(x)*G*Mr(x)/x**2*x*(b-a)/n
        return s/rho(r)
    Mb=0.2*0.156*M; Rsp=1.83*R2
    out=[]; nsoft=0; tot=0
    for k in range(60):
        r=Rsp*10**(-1.7+1.7*(k+0.5)/60); s2=sig2(r)
        gN=G*Mb/r**2; g,y=law(gN); gD=g-gN; gc=G*fc*Mr(r)/r**2; x=gc/gD
        sel=Apol*abs(G2(y))*((x/xstar(gN))**2-1); spring=1.5*kap*fc*rho(r)*s2
        soft = spring > sel; w=r**3; tot+=w; nsoft+=w*soft
        if k in (12,35,52): out.append(f'r={r/Rsp:.2f}Rsp: x={x:.2f} sel={sel:.1e} ress={spring:.1e}')
    print(f'1e{lM} : volume where the F2 spring beats the selection (quadratic form, Jeans) = {nsoft/tot:.1%} | '+' | '.join(out))
