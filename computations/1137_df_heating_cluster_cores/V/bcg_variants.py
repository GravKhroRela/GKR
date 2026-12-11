"""Dossier 1137 (V): gamma_tot of the final snapshot with the final-BCG variants (0.7e12, 1.5e12, 3e12 Msun,
R_e = 30 kpc).  Analysis-only swap of the final BCG; the simulated satellites are not rescaled."""
import sys
sys.path.insert(0, '.')
from analyse import measure
for run in sys.argv[1:]:
    g = [measure(run, 3, Ms=M)['gtot'] for M in (0.7e12, 1.5e12, 3e12)]
    print(f'{run:12s} gtot(M*=0.7e12, 1.5e12, 3e12) = ' + ', '.join(f'{x:.3f}' for x in g))
