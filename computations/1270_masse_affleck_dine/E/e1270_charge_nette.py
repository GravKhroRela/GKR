# Dossier 1270, E : variante « seule la charge nette survit » (m = (rho_c/s)/(|eps| K)), lue dans e1270/grille.json
import json, numpy as np
d=json.load(open('e1270/grille.json'))
L=[]
for cH in (1.0,3.0,10.0):
    for A in (0.1,0.3,1.0):
        s=[r for r in d['rows'] if r['cH']==cH and r['A']==A]
        mn=np.array([r['m_net_eV'] for r in s]); e=np.array([abs(r['eps']) for r in s])
        L.append(f"c_H={cH:4.1f} A={A}: m (charge nette seule) med {np.median(mn):.1f} eV, min {mn.min():.1f} eV ; part de phases avec |eps|<0,1*max : {np.mean(e<0.1*e.max()):.2f}")
txt="\n".join(L); open('e1270/charge_nette_out.txt','w').write(txt+"\n"); print(txt)
