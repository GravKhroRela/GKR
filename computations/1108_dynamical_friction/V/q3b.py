from v1108 import *
GYR = KPC_KMS_GYR
def Lsoft(r, b): return 0.5*np.log(1+(r/b)**2)
def gkr_factor(P, r):
    # correction of the generalised log from the omega cut-off (computed with b = r/10)
    V = P['Vc']; b = r/10
    return L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], V, 1/r, 1/b)[0]/np.log(10)

def decay_time(M, ri, b0, kind, tmax=100):
    def rhs(t, y):
        r = y[0]
        if kind == 'GKR':
            P = charge_profile(Mb_real, r); V = P['Vc']
            bmin = max(G*M/V**2, b0)
            F = 4*np.pi*G**2*M**2*P['rho']/V**2*Lsoft(r, bmin)*gkr_factor(P, r)
        else:
            V = np.sqrt(G*(Mnfw(r)+Mb_real(r))/r); s = sigma_nfw(r)
            bmin = max(G*M/V**2, b0)
            F = 4*np.pi*G**2*M**2*rho_nfw(r)/V**2*Lsoft(r, bmin)*chi(V/(np.sqrt(2)*s))
        return [-F*r/(M*V)]
    ev = lambda t, y: y[0]-3.0; ev.terminal = True
    sol = solve_ivp(rhs, [0, tmax/GYR], [ri], events=ev, max_step=0.1/GYR, rtol=1e-5)
    return sol.t_events[0][0]*GYR if len(sol.t_events[0]) else np.inf
print("numeric circular decay from r_i to 3 kpc (soft log, b0 = 1 kpc (M/1e10)^0.5):")
for ri in (100, 200):
  for q in (1/3, 1/10, 1/30, 1/100, 1/1000):
    M = q*1e12; b0 = (M/1e10)**0.5
    tg = decay_time(M, ri, b0, 'GKR'); tc = decay_time(M, ri, b0, 'NFW')
    print(f"  ri={ri} q=1/{1/q:<5.0f}: t_GKR = {tg:7.2f}  t_LCDM(NFW) = {tc:7.2f} Gyr  ratio {tc/tg if np.isfinite(tg) else np.nan:.2f}")

print("\nLMC backward orbit (fixed MW, point LMC, v_r=64, v_t=314 at r=50; friction reversed):")
def acc_field(kind, x, v, M, b0):
    r = np.linalg.norm(x); V = np.linalg.norm(v)
    if kind == 'GKR':
        P = charge_profile(Mb_real, min(r, 360.0))
        gtot = (P['gb']+P['q']) if r <= 360 else (P['gb']+P['q'])*(360/r)**2
        rho = P['rho'] if r <= 360 else 0.0
        bmin = max(G*M/V**2, b0)
        Lf = Lsoft(r, bmin)*(gkr_factor(P, min(r, 360.0)) if r <= 360 else 0)
        chiv = 1.0
    else:
        gtot = G*(Mnfw(r)+Mb_real(r))/r**2
        rho = rho_nfw(r); s = sigma_nfw(r)
        bmin = max(G*M/V**2, b0); Lf = Lsoft(r, bmin); chiv = chi(V/(np.sqrt(2)*s))
    a = -gtot*x/r
    fr = -4*np.pi*G**2*M*rho/V**2*Lf*chiv*v/V
    return a, fr
def back(kind, M, b0, T=6.0, fric=True):
    def rhs(t, y):
        x, v = y[:3], y[3:]
        a, fr = acc_field(kind, x, v, M, b0)
        return np.r_[v, a + (fr if fric else 0)]
    y0 = np.r_[50.0, 0, 0, 64.0, 314.0, 0]
    # integrate backward: t from 0 to -T
    sol = solve_ivp(rhs, [0, -T/GYR], y0, max_step=0.01/GYR, rtol=1e-7, atol=1e-6, dense_output=True)
    ts = np.linspace(0, -T/GYR, 6001); xs = sol.sol(ts)[:3]
    r = np.linalg.norm(xs, axis=0)
    # find previous pericentre and apocentre
    i_apo = np.argmax(r[:3000]); # within 3 Gyr
    rmax = r.max()
    peri = [(ts[i]*GYR, r[i]) for i in range(1, len(r)-1) if r[i] < r[i-1] and r[i] < r[i+1]]
    apo = [(ts[i]*GYR, r[i]) for i in range(1, len(r)-1) if r[i] > r[i-1] and r[i] > r[i+1]]
    return rmax, peri[:3], apo[:3]
for kind in ('GKR', 'NFW'):
  for M in (1e11, 1.4e11):
    for fric in (False, True):
      rmax, peri, apo = back(kind, M, 8.0, fric=fric)
      print(f"  {kind} M={M:.1e} friction={fric!s:5s}: r_max(6 Gyr)={rmax:6.0f} kpc ; previous peri {[(round(a,2),round(b)) for a,b in peri]} ; apo {[(round(a,2),round(b)) for a,b in apo]}")
