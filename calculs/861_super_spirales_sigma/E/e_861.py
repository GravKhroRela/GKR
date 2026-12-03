import numpy as np, csv
from scipy.integrate import quad
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674; SIG=248e3; fc=0.84
mf=lambda x: (x*x/2-2*x**3/3) if x<1e-3 else np.log1p(x)-x/(1+x)
t812={'NGC0338':(5.49,-0.064,-0.181,0.050,0.112),'NGC1167':(3.85,0.013,-0.065,0.052,0.113),'NGC1324':(6.06,-0.004,-0.139,0.046,0.110),
'NGC2599':(6.51,-0.093,-0.168,0.094,0.137),'NGC2713':(9.08,-0.046,-0.282,0.053,0.113),'NGC2862':(5.30,-0.047,-0.174,0.044,0.109),
'NGC5440':(5.22,0.038,-0.069,0.046,0.110),'NGC5533':(4.37,-0.023,-0.060,0.043,0.109),'NGC5635':(4.79,0.115,0.010,0.039,0.107),
'NGC5790':(7.83,-0.035,-0.242,0.052,0.113),'UGC02849':(9.23,-0.050,-0.229,0.083,0.130),'UGC02885':(7.33,0.013,-0.132,0.051,0.112),
'UGC08179':(10.39,0.030,-0.197,0.044,0.109),'UGC12591':(7.17,0.120,-0.081,0.057,0.115),'UGC12811':(9.77,0.020,-0.234,0.061,0.117)}
rows=[r for r in csv.reader(open('donnees/donnees_web/diteodoro23_tables.csv')) if r and not r[0].startswith('#')][1:]
def sig_window(lMh,Ms,Mg,Rd):
    M=10**lMh*MS; H=67.4e3/(1e3*KPC); R2=(3*M/(4*np.pi*200*3*H**2/(8*np.pi*G)))**(1/3); c=10**(0.905-0.101*np.log10(10**lMh*h/1e12)); rs=R2/c
    rhos=M/(4*np.pi*rs**3*mf(c)); rho=lambda r: rhos/((r/rs)*(1+r/rs)**2)
    Mb=lambda r: Ms*(1-np.exp(-r/Rd)*(1+r/Rd))+Mg*(1-np.exp(-r/(2*Rd))*(1+r/(2*Rd)))
    Mt=lambda r: fc*M*mf(r/rs)/mf(c)+Mb(r)
    sJ=lambda r: np.sqrt(quad(lambda t: rho(np.exp(t))*G*Mt(np.exp(t))/np.exp(t),np.log(r),np.log(100*R2),limit=400)[0]/rho(r))
    return [sJ(k*Rd) for k in (4,5,6,7,8)]
ok=0
for r in rows:
    n=r[0]; Rd=t812[n][0]*KPC; dL,dF,sL,sF=t812[n][1:]; Ms=10**float(r[3])*MS; Mg=10**float(r[5])*MS; lMh=float(r[8]); e=float(r[9])
    res=[]
    for l in (lMh-e,lMh,lMh+e):
        s=np.array(sig_window(l,Ms,Mg,Rd)); res.append('FIGE' if (s>SIG).all() else ('LOI' if (s<SIG).all() else 'MIXTE'))
        if l==lMh: smin,smax=s.min()/1e3,s.max()/1e3
    p=res[1]; okL=abs(dL)<=2*sL; okF=abs(dF)<=2*sF
    conc=(p=='LOI' and okL) or (p=='FIGE' and okF) or (p=='MIXTE' and (okL or okF)); ok+=conc
    print(f"{n:9s} logMh {lMh:.1f}+-{e:.1f} sigma_J {smin:.0f}-{smax:.0f} km/s -> {p:5s} (-1s:{res[0]}, +1s:{res[2]}) | loi ok={okL} fige ok={okF} | {'concordant' if conc else 'DISCORDANT'}")
print(f"concordants : {ok}/15")
