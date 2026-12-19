"""1226 V - phonon exchange in the pseudo-spin channel and the Froehlich mirror.
(a) even phonon (coupled to any f(lam)): exchange gives a functional of lam only; poles stay stationary;
    for f = lam the local part adds +g^2/2K to the pair (A^2) coefficient.
(b) odd phonon (coupled to signed A): local exchange gives -(g^2/2K) A^2; single-mode gap equation.
(c) Froehlich mirror: jellium (Bardeen-Pines) vs GKR rotors with exact static compensation (critical stiffness)."""
import numpy as np
from scipy.optimize import minimize_scalar
rng = np.random.default_rng(1226)

lam = lambda u: np.sin(np.pi * u / 2)**2
A = lambda u: np.sin(np.pi * u) / 2

print("== (a) even phonon: E_eff(u) = E0(lam) - g^2 f(lam)^2 / 2K")
worst = 0.0
for trial in range(200):
    c = rng.normal(size=5)
    E0 = lambda l: c[0] * l + c[1] * l**2 + c[2] * l**3
    a = rng.normal(size=3)
    f = lambda l: a[0] * l + a[1] * l**2 + a[2] * np.sqrt(l + 0.1)
    g2K = abs(rng.normal())
    Eeff = lambda u: E0(lam(u)) - 0.5 * g2K * f(lam(u))**2
    h = 1e-6
    for u0 in (0.0, 1.0):
        d = (Eeff(u0 + h) - Eeff(u0 - h)) / (2 * h)
        worst = max(worst, abs(d))
print(f"max |dE_eff/du| at the poles over 200 random even couplings: {worst:.2e}  (poles stationary)")
l = np.linspace(0, 1, 11); g2K = 0.7
lhs = -0.5 * g2K * l**2
rhs = -0.5 * g2K * l + 0.5 * g2K * l * (1 - l)
print(f"f = lam: -(g^2/2K) lam^2 = -(g^2/2K) lam + (g^2/2K) A^2   max diff {np.max(abs(lhs-rhs)):.1e}  -> pair coefficient += g^2/2K (repulsive)")
# pseudo-spin reading: lam(1-lam) = |n_perp|^2/4 = (1 - n_z^2)/4  (easy axis)
nz = 1 - 2 * l
print(f"A^2 = (1 - n_z^2)/4: max diff {np.max(abs(l*(1-l) - (1-nz**2)/4)):.1e}")
# uniform mean field of anisotropic exchange: -(Jz/2) n_z^2 - (Jp/2) n_perp^2 = -(Jz/2) + ((Jz-Jp)/2) n_perp^2
Jz, Jp = 0.8, 0.3
th = np.linspace(0, np.pi, 7)
e1 = -(Jz / 2) * np.cos(th)**2 - (Jp / 2) * np.sin(th)**2
e2 = -(Jz / 2) + ((Jz - Jp) / 2) * np.sin(th)**2
print(f"pair channel coefficient = (J_z - J_perp)/2 * |n_perp|^2 : check {np.max(abs(e1-e2)):.1e}  (attraction iff J_perp > J_z)")

print("\n== (b) odd phonon coupled to signed A, local: E = E0 - (g^2/2K) A^2 ; single-mode gap equation")
for U0, c in [(0.3, -1.0), (0.9, -1.0), (1.2, -1.0)]:
    E = lambda t: U0 * np.sin(t / 2)**2 + c * np.sin(t)**2 / 4
    res = minimize_scalar(E, bounds=(0, np.pi), method='bounded', options={'xatol': 1e-12})
    t = res.x
    pred = np.arccos(U0 / abs(c)) if U0 < abs(c) else 0.0
    xi, Delta = U0, 2 * abs(c) * np.sin(t) / 2
    print(f"U0={U0}, c={c}: theta*={t:.6f} predicted {pred:.6f}; gap eq 1 = |c|/sqrt(xi^2+Delta^2) -> {abs(c)/np.hypot(xi, Delta) if t>1e-6 else float('nan'):.6f}")
print("Cooper criterion: pole lam=0 unstable iff |c| > U0 (finite threshold: no Fermi surface, no log)")

print("\n== (c) Froehlich mirror")
w = np.array([0.0, 0.3, 0.7, 0.95, 1.05, 1.5, 3.0, 10.0])   # omega / omega_resonance
jell = w**2 / (w**2 - 1)          # Bardeen-Pines: V_eff/V_TF = 1 + wq^2/(w^2-wq^2) = w^2/(w^2 - wq^2); bare repulsive (+)
gkr = -(1 - 1 / (1 - w**2))       # V_eff/(4piG/k^2): bare -1 (attractive), rotors chi(w)=chi0 wX^2/(wX^2-w^2), chi0=1
for wi, a_, b_ in zip(w, jell, gkr):
    print(f"omega/omega_res = {wi:5.2f}: jellium V/V_TF = {a_:+8.3f} ({'attr' if a_<0 else 'rep '}),  GKR V/(4piG/k^2) = {b_:+8.3f} ({'attr' if b_<0 else 'rep '})")
print("static: both exactly 0 (jellium: ions neutralize; GKR: critical stiffness U''_pol(0)=4piG).")
# general passive medium: Re chi(w) - chi(0) > 0 below the absorption band (Kramers-Kronig)
wb = np.linspace(1.0, 5.0, 4001); dw = wb[1] - wb[0]
ok = True
for trial in range(50):
    S = np.abs(rng.normal(size=wb.size)).cumsum(); S = np.convolve(S, np.ones(50) / 50, 'same'); S /= S.sum() * dw
    chi0 = 2 / np.pi * np.sum(S / wb) * dw
    for wt in [0.2, 0.5, 0.9]:
        rechi = 2 / np.pi * np.sum(wb * S / (wb**2 - wt**2)) * dw
        ok &= rechi > chi0
print(f"passive response (Im chi >= 0 on [1,5]): Re chi(omega) > chi(0) for omega below band in all 150 cases: {ok}")
print("=> with chi(0) = 1 (critical stiffness), the retarded window below the rotor band is REPULSIVE between charge quanta.")
