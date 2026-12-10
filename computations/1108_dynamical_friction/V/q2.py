from v1108 import *
print("=== Q2: drag, F = 4 pi G^2 M^2 rho/V^2 * L ===")
print("check analytic vs numeric (r=50, V=Vc, b_min=1):")
P = charge_profile(Mb_real, 50.0)
Ln = L_linear(P['rho'], P['npar'], P['nperp'], P['Vc'], 1/50, 1.0, np.pi/2)
La, kr = L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], P['Vc'], 1/50, 1.0)
Lrad = L_linear(P['rho'], P['npar'], P['nperp'], P['Vc'], 1/50, 1.0, 0.0)
print(f"  numeric perp {Ln:.4f}  analytic {La:.4f}  radial-motion {Lrad:.4f}  k_res,min*r = {kr*50:.3f}")
# uniform infinite medium (no geometric cut): L vs ln(V/(w b))
Linf = L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], P['Vc'], 1e-8, 1.0)[0]
w = np.sqrt(4*np.pi*G*P['rho']*P['nperp'])
print(f"  infinite medium: L = {Linf:.3f} ; Bohr ln(V/(w_perp b)) = {np.log(P['Vc']/w):.3f}")

for bmin in (1.0, 3.0):
  print(f"\n b_min = {bmin} kpc, circular orbit V = Vc(law); LCDM: SIS sigma=Vc/sqrt2 (X=1), NFW 1e12 c=10 + Jeans sigma")
  print("   r    Vc   L_lin(perp) L_lin(rad) L_Bohr  lnL_CDM  rho_c/rho_SIS  F/F_SIS  F/F_NFW  rho_c/rho_NFW  X_NFW chi_NFW")
  for r in (20, 50, 100, 200):
    P = charge_profile(Mb_real, r); V = P['Vc']
    Lp = L_linear_perp_analytic(P['rho'], P['npar'], P['nperp'], V, 1/r, 1/bmin)[0]
    Lr = L_linear(P['rho'], P['npar'], P['nperp'], V, 1/r, 1/bmin, 0.0)
    w0 = np.sqrt(4*np.pi*G*P['rho']*P['nperp'])
    LB = np.log(min(r, V/w0)/bmin)
    Lc = np.log(r/bmin)
    rho_sis = 200.0**2/(4*np.pi*G*r**2)     # protocol LCDM isothermal, Vc=200
    # protocol comparison: same V for both (V=200 in SIS); the force ratio at fixed M, V
    Fsis = rho_sis*chi(1.0)*Lc
    FG = P['rho']*Lp
    # rescale velocity: F ~ rho/V^2 ; compare at each model's own circular speed
    Fg_own = FG/V**2; Fsis_own = Fsis/200.0**2
    s = sigma_nfw(r); Vn = np.sqrt(G*(Mnfw(r)+Mb_real(r))/r); X = Vn/(np.sqrt(2)*s)
    Fn_own = rho_nfw(r)*chi(X)*Lc/Vn**2
    print(f"  {r:4d} {V:5.0f}   {Lp:7.3f}    {Lr:7.3f}   {LB:6.3f}  {Lc:6.3f}    {P['rho']/rho_sis:6.3f}      {Fg_own/Fsis_own:5.2f}    {Fg_own/Fn_own:5.2f}    {P['rho']/rho_nfw(r):6.2f}     {X:4.2f}  {chi(X):.3f}")
# same-density, same-V ratio (pure kinematic factor)
print("\n pure kinematic ratio at equal rho and V (SIS, X=1): 1/chi(1) =", round(1/chi(1.0),3))
# MW protocol model (flat Vc=200, M_b point): rho_c = rho_SIS exactly
print("\n protocol model (Vc=200 flat, Mb=6e10 point): q = Vc^2/r - GMb/r^2, rho_c = Vc^2/(4piG r^2)")
for bmin in (1.0,):
  for r in (20, 50, 100, 200):
    q = 200.0**2/r - G*6e10/r**2; gb = G*6e10/r**2
    # nu from q (protocol charge field)
    npar, nperp = Vpp(q), Vp(q)/q
    rho = 200.0**2/(4*np.pi*G*r**2)
    Lp = L_linear_perp_analytic(rho, npar, nperp, 200.0, 1/r, 1/bmin)[0]
    Lc = np.log(r/bmin)
    w0 = np.sqrt(4*np.pi*G*rho*nperp)
    print(f"  r={r:4d}: q/a0={q/a0:.3f} nu_par={npar:.3f} nu_perp={nperp:.3f} w_perp/Om={w0*r/200:.3f} V/w_perp={200/w0:6.1f} kpc  L_lin={Lp:.3f} lnL={Lc:.3f}  F_GKR/F_SIS={Lp/(chi(1)*Lc):.2f}")
