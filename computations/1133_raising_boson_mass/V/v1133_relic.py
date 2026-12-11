"""Hypothetical thermal-relic alternative (NOT the v26 assumption): complex scalar, g=2,
decoupled relativistic. n/s = 45 zeta(3) g /(2 pi^4 g*s). Required n/s = 0.44 (1 eV/m) (article).
Also Delta N_eff = (4/7) g (10.75/g*s)^(4/3) if decoupled relativistic."""
import numpy as np
z3=1.2020569
for m in (1.8,10,30,100,300):
    need=0.44/m
    gs=45*z3*2/(2*np.pi**4)/need
    print(f"m={m:6.1f} eV: required n/s={need:.2e}; thermal relic gives it if g*s_dec={gs:6.1f}"
          f"  -> DeltaN_eff={4/7*2*(10.75/max(gs,10.75))**(4/3):.3f} (if g*s>=10.75)")
