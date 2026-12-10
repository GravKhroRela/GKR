from v1108 import *
GYR = KPC_KMS_GYR
print("=== Q3: merger times, quasi-circular, Vc=200 SIS-like host, M_host=1e12 ===")
Mh = 1e12; Vc = 200.0
def t_formula(r, M, lnL, C):   # t = r^2 Vc /(2 C G M lnL);  C=chi(1)=0.428 -> 1.17
    return r**2*Vc/(2*C*G*M*lnL)*GYR
tdyn = r200/np.sqrt(G*M200/r200)*GYR
print(f" tau_dyn(r200/V200) = {tdyn:.2f} Gyr")
print("  q      M_s       lnL   t_CDM(100) t_GKR(100) t_CDM(r200) t_GKR(r200) t_BK08(r200,circ) t_BK08*GKR")
for q in (1/3, 1/10, 1/30, 1/100, 1/1000):
    M = q*Mh; lnL = np.log(1+1/q)
    tc1 = t_formula(100, M, lnL, chi(1)); tg1 = t_formula(100, M, lnL, 1.0)
    tc2 = t_formula(r200, M, lnL, chi(1)); tg2 = t_formula(r200, M, lnL, 1.0)
    bk = tdyn*0.216*(1/q)**1.3/np.log(1+1/q)*np.exp(1.9*1.0)*1.0
    print(f"  1/{1/q:<5.0f} {M:8.1e}  {lnL:5.2f}   {tc1:8.2f}  {tg1:8.2f}   {tc2:8.2f}  {tg2:8.2f}     {bk:8.2f}        {bk*chi(1):7.2f}")

print("\n numeric decay with r-dependent L (law model, real baryons), b_min = max(GM/V^2, b0), from r_i:")
def decay_time(M, ri, b0, kind):
    def rhs(t, y):
        r = y[0]
        if r < 2: return [0.0]
        if kind == 'GKR':
            P = charge_profile(Mb_real, r); V = P['Vc']
            bmin = max(G*M/V**2, b0)
            if bmin >= r: L = 0.0
            else: L = L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], V, 1/r, 1/bmin)[0]
            F = 4*np.pi*G**2*M**2*P['rho']/V**2*L
        else:
            V = np.sqrt(G*(Mnfw(r)+Mb_real(r))/r); s = sigma_nfw(r)
            bmin = max(G*M/V**2, b0); L = max(np.log(r/bmin), 0)
            F = 4*np.pi*G**2*M**2*rho_nfw(r)/V**2*L*chi(V/(np.sqrt(2)*s))
        # d(rV)/dt = -F r / M, with d(rV)/dr ~ V (flat) -> dr/dt = -F r/(M V)
        return [-F*r/(M*V)]
    ev = lambda t, y: y[0]-2.0; ev.terminal = True
    sol = solve_ivp(rhs, [0, 200/GYR], [ri], events=ev, max_step=0.2/GYR, rtol=1e-5)
    return sol.t_events[0][0]*GYR if len(sol.t_events[0]) else np.inf
for q in (1/3, 1/10, 1/30, 1/100):
    M = q*Mh
    b0 = 1.0*(M/1e10)**0.5   # half-mass radius scaling ~ kpc
    tg = decay_time(M, 100, b0, 'GKR'); tc = decay_time(M, 100, b0, 'NFW')
    print(f"  1/{1/q:<5.0f} M={M:.1e} b0={b0:.1f}: t_GKR = {tg:6.2f} Gyr, t_LCDM(NFW, Chandrasekhar) = {tc:6.2f} Gyr, ratio {tc/tg:.2f}")

print("\n Named satellites (protocol formula, circular at current r; lnL = ln(1+Mh/Ms)):")
sats = [("LMC", 1.4e11, 50), ("SMC low", 5e9, 62), ("SMC high", 2e10, 62),
        ("Sgr now", 4e8, 18), ("Sgr progenitor", 1e10, 60), ("Fornax", 1e9, 147), ("Fornax pre-infall", 2e10, 147)]
for n, M, r in sats:
    lnL = np.log(1+Mh/M)
    print(f"  {n:18s} M={M:7.1e} r={r:4d}: t_CDM = {t_formula(r,M,lnL,chi(1)):8.2f} Gyr ; t_GKR = {t_formula(r,M,lnL,1.0):8.2f} Gyr")

print("\n=== Q4a: bars, Omega_b = 38 km/s/kpc, real baryons ===")
Ob = 38.0
print("   r   Om   w_perp  w_par  2Ob in band?  4Ob in band?  rho_c  rho_NFW  X_NFW chi  L_GKR  lnL   F_GKR/F_NFW")
for r in (2, 3, 4, 5, 6, 7, 8):
    P = charge_profile(Mb_real, r)
    Om = P['Vc']/r; Oc = np.sqrt(4*np.pi*G*P['rho'])
    wp, wa = Oc*np.sqrt(P['nperp']), Oc*np.sqrt(P['npar'])
    V = Ob*r; bmin = 1.0
    L = L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], V, 1/r, 1/bmin)[0] if r > bmin else 0
    s = sigma_nfw(r); X = V/(np.sqrt(2)*s)
    Lc = np.log(r/bmin)
    ratio = P['rho']*L/(rho_nfw(r)*chi(X)*Lc)
    print(f"  {r:2d} {Om:5.1f}  {wp:6.1f} {wa:6.1f}   {wp<=2*Ob<=wa!s:5s}        {wp<=4*Ob<=wa!s:5s}     {P['rho']:.3e} {rho_nfw(r):.3e}  {X:4.2f} {chi(X):.3f}  {L:5.2f}  {Lc:4.2f}   {ratio:6.2f}")

print("\n=== Q4c: MOND comparison at 50 kpc (baryons only) ===")
r = 50.0
rho_sis = 200**2/(4*np.pi*G*r**2)/1e9
ne = 1.35e-2/r**1.5                 # Miller & Bregman 2015, beta=0.5
rho_gas = 1.15*1.6726e-24*ne/6.77e-23
rho_st = 1e-4*(r/8)**-3.5
boost = np.sqrt(a0/(G*6e10/r**2))
print(f"  rho_SIS={rho_sis:.2e}, rho_gas={rho_gas:.2e}, rho_*halo={rho_st:.2e} Msun/pc^3; MOND boost <~ {boost:.1f}")
print(f"  F_MOND/F_LCDM <~ {(rho_gas+rho_st)/rho_sis*boost/chi(1):.3f} (upper bound, cold baryons, full boost)")
