"""Q1: date of polarisation (K_sp > K_u) along mean LCDM mass histories; top-hat collapse."""
from common import *
zs = np.concatenate([np.linspace(0, 2, 21), np.linspace(2.25, 8, 24)])
print(f"# a0={A0:.0f} (km/s)^2/kpc  K_u={K_U:.2e}  Vinf={vinf(K_U):.2f}")
print("# history  Vmax0  M200(0)  | z_pol  t_pol(Gyr)  M(z_pol)/M0  Vmax(z_pol)  Vmax(z_pol)/Vmax0 | z at which M=0.5M0 ; Ksp/Ku at z=1,2,3,4")
rows = []
for hname, hf in (("Fakhouri10", hist_fakhouri), ("Wechsler02", hist_wechsler)):
    for V0 in (15, 20, 23, 25, 30, 35, 40, 50, 60, 80):
        M0 = M200_of_Vmax(V0)
        Mz = hf(M0)
        ratio = []
        vm = []
        for z in zs:
            K, p, r200, c, R = Ksp_nfw(Mz(z), z)
            ratio.append(K / K_U); vm.append(vmax(p))
        ratio = np.array(ratio); vm = np.array(vm)
        # earliest (highest) z from which Ksp>Ku holds down to z=0 ; and first crossing going forward
        above = ratio > 1
        if not above.any():
            zp = np.nan; fM = np.nan; vp = np.nan
        else:
            i = np.where(above)[0].max()        # highest z with Ksp>Ku
            # find first z (from high to low) crossing: last index where below then above going down
            j = len(zs) - 1
            while j > 0 and not above[j]: j -= 1
            # j highest above; check monotonic: find highest z where it becomes above coming from high z
            if j == len(zs) - 1:
                zp = zs[j]
            else:
                zp = brentq(lambda z: Ksp_nfw(Mz(z), z)[0] / K_U - 1, zs[j], zs[j + 1], xtol=1e-3)
            fM = Mz(zp) / M0; vp = vmax(nfw_at(Mz(zp), zp)[0])
        zhalf = brentq(lambda z: Mz(z) / M0 - 0.5, 0, 15)
        rr = [np.interp(z, zs, ratio) for z in (1, 2, 3, 4)]
        print(f"{hname:10s} {V0:4.0f} {M0:.2e} | {zp:5.2f} {age(zp) if np.isfinite(zp) else np.nan:6.2f} {fM:6.3f} {vp:6.1f} {vp/V0:5.2f} | z_half={zhalf:4.2f} ; "
              + " ".join(f"{x:6.2f}" for x in rr), flush=True)
        rows.append((hname, V0, M0, zp, fM, vp))
np.save("q1_rows.npy", np.array([(r[1], r[2], r[3], r[4], r[5]) for r in rows]))

# ---- top-hat isolated collapse: uniform sphere of mass M at parameter theta, collapse at z_c ----
print("\n# Top-hat: final M200-like mass M, collapse (theta=2pi) at z_c ; first theta at which Ksp(uniform sphere, edge=its radius)>Ku")
def tophat_obj(M, R, z, n=300):
    r = np.concatenate([[0.0], np.geomspace(1e-3 * R, R, n)])
    rho0 = 3 * M / (4 * np.pi * R**3)
    rho = np.full_like(r, rho0)
    q = G * M * (r / R)**3 / np.maximum(r, 1e-30)**2; q[0] = 0
    core.DPEN = Dpen(z)
    return Obj(r, rho, q, "", True), rho0
for zc in (1.0, 2.0, 4.0, 6.0):
    for M in (3e8, 1e9, 3e9, 1e10):
        # linear: delta_c reached at z_c ; top-hat in EdS-like approx: t(theta) = t_c (theta - sin theta)/(2 pi)
        tc = age(zc)
        out = None
        for th in np.linspace(0.5, 2 * np.pi, 400):
            t = tc * (th - np.sin(th)) / (2 * np.pi)
            if t < age(30): continue
            z = z_of_lookback(age0() - t)
            dens = 9 * (th - np.sin(th))**2 / (2 * (1 - np.cos(th))**3)    # rho/rho_m(t) (EdS)
            rho_in = dens * OM * RHOCRIT0 * (1 + z)**3
            if th > 1.9 * np.pi: rho_in = max(rho_in, 18 * np.pi**2 * OM * RHOCRIT0 * (1 + zc)**3)
            R = (3 * M / (4 * np.pi * rho_in))**(1 / 3)
            o, _ = tophat_obj(M, R, z)
            if o.K_spont() > K_U and rho_in > thr_coex(z) * rhobar(z):
                out = (th, z, dens, R); break
        # virialised state at z_c (r_vir = R_ta/2)
        rv = (3 * M / (4 * np.pi * 18 * np.pi**2 * OM * RHOCRIT0 * (1 + zc)**3))**(1 / 3)
        Kv = tophat_obj(M, rv, zc)[0].K_spont()
        Vc = np.sqrt(G * M / rv)
        if out:
            th, z, dens, R = out
            print(f"z_c={zc:3.1f} M={M:.0e} Vc_vir={Vc:5.1f} Ksp_vir/Ku={Kv/K_U:7.2f} | first pol at theta/pi={th/np.pi:4.2f} z={z:5.2f} rho/rho_m={dens:6.1f} "
                  f"{'(expanding)' if th < np.pi else '(collapsing)'}")
        else:
            print(f"z_c={zc:3.1f} M={M:.0e} Vc_vir={Vc:5.1f} Ksp_vir/Ku={Kv/K_U:7.2f} | never during collapse")
