"""1216 / V - Q3: Milky Way. For trial activity profiles lam(r) (author's plane profile, mapped so u'(0)=0,
half-activity radius R_h, decay length ell_eff), put the labelled charge in its exact cold equilibrium
    lam V'(q) - (1-lam)^2 q = g_b + sig*^2 |lam'|        (R_M = 0, increasing branch, q < a0)
with N fixed (inventory = law charge at r_ex = 180 kpc), then:
  - evaluate the existence condition  F = Pi(lam_c) + B + C - Jc  (must vanish with v26 terms only);
  - compute pointwise the extra rotor gain J(r) = -P(r) that would make lam(r) stationary:
        J(r) = Pi'(lam) - sig*^2 rho + P_q(lam,q) - K_u(u'' + 2u'/r)/lam_u ,
    and check  int |lam'| J dr = F  (identity of v1);
  - compare J with the rotor scales: D, q^2/8piG, co-energy U1*(g)/4piG, U1(a0)/4piG, vacuum energy B^2/4piG.
"""
import numpy as np
from scipy.integrate import simpson
from lib1216 import *

bar = Hernquist(6e10, 3.0)
REX = 180.0
N = REX**2 * q_law(bar.gb(REX)) / G


def bisect(f, lo, hi, n=80):
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        neg = f(mid) < 0
        lo, hi = np.where(neg, mid, lo), np.where(neg, hi, mid)
    return 0.5 * (lo + hi)


def charge_equilibrium(r, lam, lamp):
    gb = bar.gb(r)
    om2 = (1 - lam)**2
    qmax = A0 * (1 - 1e-13) * np.ones_like(r)
    qlo = bisect(lambda q: lam * d2V(q) - om2, np.zeros_like(r), qmax)
    rhs = gb + SIGS**2 * np.abs(lamp)
    qeq = bisect(lambda q: lam * dV(q) - om2 * q - rhs, qlo, qmax)
    Meq = r**2 * qeq / G
    return qeq, Meq


def run(Rh, ell, verbose=False):
    prof = PlaneProfile(Rh, ell)
    rmax = np.sqrt(Rh**2 + 60 * Rh * ell) + 50
    r = np.concatenate([np.geomspace(0.02, 5, 2000)[:-1], np.linspace(5, rmax, 60000)])
    lam, u, up, upp = prof.fields(r)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp)
    i_c = np.argmax(Meq >= N) if np.any(Meq >= N) else len(r) - 1
    mono = bool(np.all(np.diff(Meq[:i_c + 1]) > 0))
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2)
    rho[i_c:] = 0.0
    gb = bar.gb(r)
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG * (1 - lam[-1])**2
    Jc = simpson(rho * (dV(q) - gb), x=r)
    X0 = KU * up[0]**2 / 2 - Pi(lam[0]) + ((1 - lam[0]) * V(q[0]) + (1 - lam[0])**2 * q[0]**2 / 2) / FOURPIG
    F = -X0 + B + C - Jc
    J = dPi(lam) - SIGS**2 * rho + Pq(lam, q) - KU * (upp + 2 * up / r) / np.where(lamu > 1e-300, lamu, 1e-300)
    w = -lamp
    ok = lam > 1e-9
    FJ = simpson(np.where(ok, w * J, 0.0), x=r)
    ih = np.argmin(np.abs(r - Rh))
    gtot = gb[ih] + q[ih]
    out = dict(Rh=Rh, ell=ell, lc=lam[0], rc=r[i_c], mono=mono, Pi=Pi(lam[0]), B=B, C=C, Jc=Jc, F=F, FJ=FJ,
               Jh=J[ih], Jmax=np.max(np.where(ok, J, -np.inf)), qh=q[ih], gh=gtot,
               q2h=q[ih]**2 / (2 * FOURPIG), Ustar=U1_star(gtot) / FOURPIG, Sh=SIGS**2 * rho[ih])
    if verbose:
        out['prof'] = (r, lam, q, rho, J)
    return out


if __name__ == "__main__":
    print(f"MW: M_b = 6e10 (Hernquist a = 3 kpc), N = M_law(r_ex=180) = {N:.4e} Msun, q_N(r_ex) = {G*N/REX**2:.1f} (km/s)^2/kpc = {G*N/REX**2/A0:.4f} a0")
    print(f"D = {D:.4e}; Pi(1) = {Pi(1):.3e} = 0.5 D; q_N(r_ex)^2/8piG = {(G*N/REX**2)**2/(2*FOURPIG):.3e} = {(G*N/REX**2)**2/(2*FOURPIG)/D:.2f} D;"
          f" U1(a0)/4piG = {U1(A0*(1-1e-15))/FOURPIG/D:.3e} D; vacuum energy (6a0)^2/4piG = {36*A0**2/FOURPIG/D:.3e} D")
    print(f"sig*^2 rho_law(r_ex) = {SIGS**2 * (np.gradient([ (rr**2*q_law(bar.gb(rr))/G) for rr in [REX-0.5, REX+0.5]])[0])/(4*np.pi*REX**2)/D:.1f} D (latent heat at the law edge)")
    print("\nAll entries in units of D = 3.45e-15 J/m^3. F = Pi(lam_c) + B + C - Jc = net inward pressure = required int|lam'| J dr.")
    hdr = (" R_h  ell_eff  lam_c  r_charge mono |  Pi(lc)    B       C       Jc   |   F     check(intJ) <J>=F/lc | J(R_h)  J_max |"
           " q(R_h)/a0 q^2/8piG U*(g)/4piG S(R_h)")
    print(hdr)
    rows = []
    for Rh in [180.0, 250.0, 350.0, 500.0]:
        for fac in [1.0, 0.5, 0.25, 0.125]:
            o = run(Rh, ELL * fac)
            rows.append(o)
            print(f" {Rh:4.0f} {o['ell']:6.1f}  {o['lc']:.3f}  {o['rc']:6.1f}  {str(o['mono'])[0]}   | {o['Pi']/D:6.3f} {o['B']/D:7.3f} {o['C']/D:7.3f} {o['Jc']/D:7.4f} |"
                  f" {o['F']/D:6.3f}  {o['FJ']/D:7.3f}    {o['F']/o['lc']/D:6.3f}  | {o['Jh']/D:6.2f} {o['Jmax']/D:7.2f} |"
                  f" {o['qh']/A0:.4f}  {o['q2h']/D:6.3f}  {o['Ustar']/D:6.3f}  {o['Sh']/D:6.3f}")
    print("\n(min over the scan of F: %.3f D at R_h=%g, ell=%.1f)" % min((o['F'] / D, o['Rh'], o['ell']) for o in rows))

    print("\nRequired gain profile J(r) for the reference case R_h = r_ex = 180 kpc, ell_eff = ell (author) and ell/4:")
    for fac in [1.0, 0.25]:
        o = run(REX, ELL * fac, verbose=True)
        r, lam, q, rho, J = o['prof']
        print(f"  ell_eff = {ELL*fac:.1f}: lam_c = {o['lc']:.3f}, charge edge {o['rc']:.1f} kpc")
        print("     r     lam     q/a0     S=sig*^2 rho   P_q(own field)   J_required    J/(q^2/8piG)")
        for rr in [20, 60, 100, 140, 180, 220, 260, 320, 400, 500]:
            i = np.argmin(np.abs(r - rr))
            if lam[i] < 1e-6:
                continue
            q2 = q[i]**2 / (2 * FOURPIG)
            print(f"   {r[i]:5.0f}  {lam[i]:.4f}  {q[i]/A0:.5f}   {SIGS**2*rho[i]/D:9.3f} D   {Pq(lam[i], q[i])/D:9.3f} D   {J[i]/D:9.3f} D   {J[i]/q2:8.2f}")
