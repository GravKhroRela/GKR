# Dossier 1270, contrôle E : sensibilité au départ h_i = H_i/m (A = 0,3 ; 4 phases)
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/E/e1270_ad.py').read().split("if __name__")[0])
import numpy as np
cs = C_s(); rcs = 0.120*1.05368e-5*1e9/2891.2
L=[]
for cH in (1.0, 3.0, 10.0):
    for hi in (10.0, 30.0, 100.0, 300.0, 1000.0):
        Ks=[run(cH,0.3,th,h_i=hi)['J']/cs for th in ((np.arange(4)+0.5)*(np.pi/3)/4)]
        L.append(f"c_H={cH:4.1f} h_i={hi:6.0f} : K med {np.median(Ks):.4f}  m {rcs/np.median(Ks):.2f} eV")
txt="\n".join(L); open('e1270/depart_out.txt','w').write(txt+"\n"); print(txt)
