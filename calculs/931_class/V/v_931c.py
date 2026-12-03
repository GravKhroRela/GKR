"""931 V, avenant 2 — même code que v_931b (importé), correspondance correcte : c_chi^2 = 1, beta/alpha = 0, B = 3, terme de masse avec alpha = 1e-7."""
import numpy as np, importlib.util, os
spec = importlib.util.spec_from_file_location('vb', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'v_931b_noyau.py'))
vb = importlib.util.module_from_spec(spec); spec.loader.exec_module(vb)
h = vb.h; H0 = vb.H0; Om_dm = 0.1201075/h**2; alpha = 1e-7
lines = []
for kh in [0.1, 1.0]:
    k = kh*h
    d0 = vb.run(k, 0.0, 1.0, 0.0, 3.0, 0.0)
    for Y in [1e-3, 1e-2]:
        for lab, M2 in [('masse', 3*Y*Om_dm*H0**2/(alpha*(1-Y))), ('sans masse', 0.0)]:
            d = vb.run(k, Y, 1.0, 0.0, 3.0, M2)
            lines.append(f'k={kh} h/Mpc  Y={Y:g}  {lab}  dP/P = {(d/d0)**2-1:.4e}')
            print(lines[-1], flush=True)
open('v931c_resultats.txt', 'w').write('\n'.join(lines)+'\n')
