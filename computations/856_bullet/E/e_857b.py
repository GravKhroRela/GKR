# Study 857 -- E. Birth possible at the centre of the BCG ? Criterion 831 : g_b >= 4.3 g_c (locally).
import numpy as np
G=6.674e-11; MS=1.989e30; KPC=3.0857e19; h=0.674
z=0.3; H=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+z)**3+0.685); RHOC=3*H**2/(8*np.pi*G)
mf=lambda x: np.log(1+x)-x/(1+x)
cas=(('cluster 1e15 + BCG 1e12 (a=17 kpc)',1e15,1e12,17,0.3,0.5),('cluster 3e14 + BCG 5e11 (a=12 kpc)',3e14,5e11,12,0.3,0.5),
     ('spiral : halo 1e12 + bulge 1e10 (a=0.7 kpc) + disc 5e10 (Rd=3 kpc)',1e12,1e10,0.7,0.0,0.5))
for nom,M2,Mb,a,zz,fc in cas:
    zz_=zz; Hh=67.4e3/(1e3*KPC)*np.sqrt(0.315*(1+zz_)**3+0.685); rc=3*Hh**2/(8*np.pi*G)
    M=M2*MS; R2=(3*M/(4*np.pi*200*rc))**(1/3); c=10**(0.905-0.101*np.log10(M2*h/1e12))*(1+zz_)**-0.5; rs=R2/c
    out=[]
    for rk in (0.1,0.3,1,3,10):
        r=rk*KPC; Mc=0.84*M*mf(r/rs)/mf(c); Mbr=Mb*MS*(r/(r+a*KPC))**2
        if 'spirale' in nom: Rd=3*KPC; Mbr+=5e10*MS*(1-np.exp(-r/Rd)*(1+r/Rd))
        out.append(f'{rk} kpc: g_b/g_c = {Mbr/Mc:.2f}')
    print(nom+' : '+' | '.join(out))
