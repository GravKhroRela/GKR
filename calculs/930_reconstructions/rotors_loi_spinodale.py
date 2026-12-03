# Reconstruction (dossier 930) — loi constitutive par rotors, écart à MOND « simple », spinodale.
# Article : section « Loi constitutive et rotors », annexe A, paragraphe « Spinodale ».
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
Gt=lambda y: y**3-((1+9*y*y)**1.5-1)/27
Dt=lambda y: y*(np.sqrt(1+9*y*y)-3*y)
# 1. intégrale des rotors : 3 int_0^{1/3} D (D - sqrt(D^2+y^2)) dD = Gt(y)
err=max(abs(3*quad(lambda D: D*(D-np.sqrt(D*D+y*y)),0,1/3)[0]-Gt(y)) for y in np.logspace(-3,2,40))
print(f"intégrale des rotors : écart max {err:.2e}")
# 2. Dt = -Gt', Dt' dans (0,1], Dt/y dans (0,1], Dt(inf) = 1/6, H(1/6) = 1/27
y=np.logspace(-4,4,20001); dGt=np.gradient(Gt(y),y)
print(f"Dt = -Gt' : écart relatif max {np.max(abs(Dt(y)+dGt)/Dt(y)):.1e} ; Dt' ∈ [{np.gradient(Dt(y),y).min():.3f}, {np.gradient(Dt(y),y).max():.3f}] ; Dt/y ∈ [{(Dt(y)/y).min():.3e}, {(Dt(y)/y).max():.4f}] ; Dt(1e4) = {Dt(1e4):.6f}")
print(f"champ faible : 1/2 y^2 + Gt(y) = y^3 - 9/8 y^4 : écart relatif à y=1e-3 : {abs(0.5*1e-6+Gt(1e-3)-(1e-9-9/8*1e-12))/1e-9:.1e}")
# 3. loi de force en phase souple (unités a0 = 1, B = 6 a0) : g_N = 2B (y - Dt), p = B Dt, g = g_N + p
B=6.0; gN=2*B*(y-Dt(y)); g=gN+B*Dt(y)
gmond=gN/2+np.sqrt(gN**2/4+gN)
i=np.argmax(abs(g/gmond-1)); print(f"écart maximal à MOND « simple » : {100*abs(g/gmond-1)[i]:.5f} % à g_N = {gN[i]:.4g} a0 ; profond : g/sqrt(g_N) -> {g[0]/np.sqrt(gN[0]):.5f} ; fort : g - g_N -> {(g-gN)[-1]:.5f} a0")
# 4. spinodale : U''(0) = 32 W_p + 6 A_pol Gt(y0) = 0, y0 = g_b/2B, W_p/A_pol = 3,27e-5
y0=brentq(lambda t: 32*3.27e-5+6*Gt(t),1e-6,1.0); gstar=2*B*y0
a0=1.132e-10; G=6.674e-11; Msun=1.989e30; pc=3.0857e16
print(f"spinodale : g* = {gstar:.6f} a0 ; Sigma* = g*/(2 pi G) = {gstar*a0/(2*np.pi*G)*pc**2/Msun:.1f} Msun/pc^2")
