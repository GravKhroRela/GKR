# Dossier 1271, E : cas de référence V_f = 200 km/s, 3 eV, R = r_ta = 2541 kpc, M = M_alg(R) (branche à deux départs).
# Si la branche n'est pas déjà en mémoire (g, M, br), la recalcule (~20 min).
exec(open('/home/claude/dossiers/1271_equilibre_global_lentilles/E/e1271_lib.py').read()) if 'Galaxie' not in globals() else None
import os, json
os.makedirs('e1271', exist_ok=True)
if not ('br' in globals() and 'g' in globals() and abs(getattr(g, 'R_kpc', 0) - 2541.3) < 1):
    g = Galaxie(200, 3.0, 2541.3); M = g.M_alg(); br, trou = g.branche2(M)
M = g.M_alg(); Emin = br[-1]['E']
RAY = [100, 200, 300, 500, 1000, 2000]
L = [f"V_f = 200 km/s, 3 eV, R = {g.R_kpc:.0f} kpc, M = M_alg = {M:.3f} M_b, E_min = {Emin:.5f} M_b V_f^2 ; {len(br)} points de branche"]
L.append("Branche : t, e, r_f (kpc), M_c/M, V_c/V_loi aux rayons " + str(RAY))
for b in br:
    e = (b['E'] - Emin)/M
    rats = [float(g.Vc_bvp(b['sol'], r)[0]/g.Vloi(r)[0]) for r in RAY]
    L.append(f"  t={b['t']:.4e} e={e:.5f} r_f={b['rf_kpc']:7.1f} Mc/M={b['Mc_frac']:.4f} " + " ".join(f"{x:.3f}" for x in rats))
for e in (0.003, 0.01, 0.02, 0.05, 0.1, 0.18):
    st = g.etat_excès(br, M, e)
    if st is None: L.append(f"e={e}: pas d'état"); continue
    rats = [float(g.Vc_bvp(st['sol'], r)[0]/g.Vloi(r)[0]) for r in RAY]
    L.append(f"ÉTAT e={e:5.3f} ok={st['ok']} t={st['t']:.5f} sqrt(kT/m)={np.sqrt(st['t'])*200:.1f} km/s r_f={st['rf_kpc']:.1f} kpc M_c/M={st['Mc_frac']:.4f} V_c/V_loi = " + " ".join(f"{x:.3f}" for x in rats))
txt = "\n".join(L); open('e1271/cas_ref_out.txt', 'w').write(txt + "\n"); print("\n".join([l for l in L if l.startswith('ÉTAT') or l.startswith('V_f')]))
