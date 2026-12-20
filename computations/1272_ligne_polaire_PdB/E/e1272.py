# E 1272 — ligne polaire -> PdB dans le modèle de couches de la GKR
# Unités : y, xi, theta en unités de l'énergie des couches ; g_b/a0 = 12 y (1-K), q/a0 = 6 y K.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

XM = 1/3

def K(y, nu=1.0, th=0.0):
    """Noyau K_{nu,theta}(y) = nu * int_0^{1/3} 3 xi tanh(E/th)/E dxi."""
    if th == 0.0:
        return nu*(np.sqrt(1+9*y*y) - 3*y)
    f = lambda x: 3*x*np.tanh(np.sqrt(x*x+y*y)/th)/np.sqrt(x*x+y*y)
    pts = [min(th, XM/2), min(10*th, XM*0.9)]
    v, _ = quad(f, 0, XM, points=pts, limit=400, epsabs=1e-15, epsrel=1e-13)
    return nu*v

def K0_exact(nu, th):           # K(0) = 3 nu th ln cosh(1/(3 th))
    x = 1/(3*th)
    return 3*nu*th*(x - np.log(2) + np.log1p(np.exp(-2*x)))

def c_exact(nu, th):            # coefficient de y^2 dans K(0)-K(y)
    return 1.5*nu*(1/th - 3*np.tanh(1/(3*th)))

out = []
P = out.append
P("Q1 — ligne theta_PB(nu) : 3 nu th ln cosh(1/3th) = 1 [D] ; approx (nu-1)/(3 nu ln2)")
for nu in [1.001, 1.01, 1.05, 1.2]:
    thx = brentq(lambda t: K0_exact(nu, t) - 1, 1e-6, 1.0, xtol=1e-15)
    thn = brentq(lambda t: K(0.0, nu, t) - 1, 1e-6, 1.0, xtol=1e-14)
    ap = (1-1/nu)/(3*np.log(2))
    P(f"  nu={nu}: th_PB exact={thx:.10e} num={thn:.10e} rel={abs(thn/thx-1):.1e} ; approx={ap:.6e} (rel {ap/thx-1:+.2e}) ; KS T=th/2={thx/2:.4e} vs xi_m(nu-1)/(2ln2)={(nu-1)/(6*np.log(2)):.4e}")
P("  K(0) exact vs numérique :")
for th in [1e-3, 1e-2, 0.1]:
    P(f"   th={th}: {K0_exact(1,th):.14f} {K(0.0,1,th):.14f}")

P("Q2 — c(theta) = (3nu/2)(1/th - 3 tanh(1/3th)) [D] ; contrôle par différence finie")
for th in [1e-3, 1e-2, 0.05, 0.2]:
    y = 1e-3*th
    cn = (K(0.0,1,th) - K(y,1,th))/y**2
    P(f"   th={th}: c exact={c_exact(1,th):.10e} num={cn:.10e} rel={abs(cn/c_exact(1,th)-1):.1e} ; 3/(2th)={1.5/th:.6e}")

# Phi(w) = (K(0)-K(y))/(3 th) avec w = y/th, limite th<<1/3
P("Q3 — Phi(w) : w<<1 -> w^2/2 ; w>>1 -> w - ln2 + O(e^{-2w})")
th = 1e-4
for w in [0.01, 0.1, 1, 2, 3, 5, 8]:
    y = w*th
    Phi = (K(0.0,1,th) - K(y,1,th))/(3*th)
    P(f"   w={w}: Phi={Phi:.10f} ; w^2/2={w*w/2:.6f} ; w-ln2={w-np.log(2):.10f} ; diff={Phi-(w-np.log(2)):.3e}")

def gq(y, nu, th):
    k = K(y, nu, th); return 12*y*(1-k), 6*y*k

def y_of_gb(gb, nu, th, ylo=1e-12, yhi=0.5):
    return brentq(lambda y: gq(y,nu,th)[0]-gb, ylo, yhi, xtol=1e-16, rtol=1e-13)

def q_law(gb):  # loi theta=0, nu=1
    y = y_of_gb(gb, 1.0, 0.0); return gq(y,1.0,0.0)[1]

P("Q3 — pente locale d ln q / d ln g_b sur la ligne (scénario b, nu = nu_c(theta))")
gbs = np.logspace(-8, -1, 29)
for th in [1e-4, 1e-3, 1e-2]:
    nuc = 1/K0_exact(1.0, th)
    qs = np.array([gq(y_of_gb(g, nuc, th), nuc, th)[1] for g in gbs])
    sl = np.gradient(np.log(qs), np.log(gbs))
    sel = [0, 4, 8, 12, 16, 20, 24, 28]
    P(f"  th={th} (nu_c={nuc:.8f}) : " + " ".join(f"[{gbs[i]:.0e}: {sl[i]:.3f}]" for i in sel))

P("Q4 — bornes à g_b = 4e-5 a0")
gb0 = 4e-5
ql = q_law(gb0); y0 = y_of_gb(gb0,1.0,0.0)
P(f"  loi theta=0 : y={y0:.6e}, q/a0={ql:.6e}")
def qa(th):  # scénario a : nu=1
    return gq(y_of_gb(gb0,1.0,th),1.0,th)[1]
def qb(th):
    nuc = 1/K0_exact(1.0, th); return gq(y_of_gb(gb0,nuc,th),nuc,th)[1]
def slope_b(th):
    nuc = 1/K0_exact(1.0, th); h=1e-3
    q1 = gq(y_of_gb(gb0*(1-h),nuc,th),nuc,th)[1]; q2 = gq(y_of_gb(gb0*(1+h),nuc,th),nuc,th)[1]
    return np.log(q2/q1)/np.log((1+h)/(1-h))
tha = brentq(lambda t: qa(t)/ql - 0.99, 1e-6, 1e-2, xtol=1e-12)
P(f"  (a) nu=1 : 99 % du supplément jusqu'à 4e-5 a0 -> theta <= {tha:.3e} (w=y/th={y0/tha:.2f}) [v28 : ~6e-4]")
thb1 = brentq(lambda t: abs(qb(t)/ql - 1) - 0.01, 1e-7, 1e-3, xtol=1e-14)
thb2 = brentq(lambda t: abs(slope_b(t)-0.5) - 0.05, 1e-7, 1e-2, xtol=1e-14)
P(f"  (b) sur la ligne : |q/q_loi - 1| <= 1 % -> theta <= {thb1:.3e} ; pente dans [0,45 ; 0,55] -> theta <= {thb2:.3e}")
P(f"      contrôle signe (b) : q/q_loi à theta={thb1:.2e} = {qb(thb1)/ql:.5f}")
P(f"      prédiction analytique (b) : dq/q ≈ th ln2/(2 y) -> theta_1% ≈ {0.02*y0/np.log(2):.3e}")

P("Q5 — épinglage : dF/dnu = G(y) <= 0 (G(0)=0) -> pas de minimum en nu [D]")
for y in [0, 1e-3, 1e-2, 0.1]:
    G = y**3 - ((1+9*y*y)**1.5 - 1)/27
    P(f"   y={y}: G(y)={G:.6e}")

P("Q6 — fermeture B contre A au point critique (theta=0, nu=1)")
def F_closure(yB, kind):
    # F = y^2/2 + G ; G = <int N (xi - E)> ; B : E^2 = xi^2 + yB^2
    # A1 (protocole) : E^2 = xi^2 + yA^2 s^2, s = sin(alpha), alpha uniforme sur la sphère, independant ; <s^2>=2/3
    # A2 (PdA physique) : E^2 = xi^2 + yA^2 (k.n)^2, xi = |cos th|/3, (k.n)^2 = sin^2 th cos^2 phi ; <(k.n)^2>=1/3
    def Gconst(y):
        return y**3 - ((1+9*y*y)**1.5 - 1)/27
    if kind == "B":
        return yB**2/2 + Gconst(yB)
    if kind == "A1":
        yA = yB/np.sqrt(2/3)
        val, _ = quad(lambda ca: Gconst(yA*np.sqrt(1-ca*ca)), 0, 1, epsabs=1e-16, epsrel=1e-12)
        return yB**2/2 + val
    if kind == "A2":
        yA = yB*np.sqrt(3)
        def inner(ct):
            xi = ct/3; st2 = 1-ct*ct
            f = lambda ph: (xi - np.sqrt(xi*xi + yA*yA*st2*np.cos(ph)**2))
            v, _ = quad(f, 0, np.pi/2, epsabs=1e-16, epsrel=1e-12)
            return 3*xi*v*(2/np.pi)           # N(xi) * moyenne en phi de (xi - E)
        v, _ = quad(lambda ct: inner(ct)/3, 0, 1, epsabs=1e-16, epsrel=1e-11, limit=200)
        return yB**2/2 + v
for yB in [1e-3, 3e-3, 1e-2]:
    FB, FA1, FA2 = (F_closure(yB,k) for k in ("B","A1","A2"))
    P(f"   yB={yB}: F_B/yB^3={FB/yB**3:.5f} F_A1/yB^3={FA1/yB**3:.5f} F_A2/yB^3={FA2/yB**3:.5f}")
P(f"   prédictions cubiques : B=1 ; A1 = <|s|^3>/<s^2>^1.5 = {(3*np.pi/16)/(2/3)**1.5:.5f} ; A2 = (4/3pi)*3^1.5 = {4/(3*np.pi)*3**1.5:.5f}")
txt = "\n".join(out)
print(txt)
open("/home/claude/dossiers/1272_ligne_polaire_PdB/E/e1272_out.txt", "w").write(txt + "\n")
