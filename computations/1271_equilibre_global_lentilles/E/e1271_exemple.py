# Dossier 1271, E : reproduction de l'exemple de la note (V_f = 200 km/s, 3 eV, R = 1 Mpc, M = 30 M_b, E = 1,5 M_b V_f^2)
exec(open('/home/claude/dossiers/1271_equilibre_global_lentilles/E/e1271_lib.py').read())
import os, json
os.makedirs('e1271', exist_ok=True)
g = Galaxie(200, 3.0, 1000.0)
br = g.branche(30.0, t_hi=3.0, t_lo=1e-5, n=90)
L = [f"branche : {len(br)} points, statuts ok = {all(b['ok'] for b in br)} ; t de {br[0]['t']:.3g} à {br[-1]['t']:.3g}"]
Emin = br[-1]['E']; L.append(f"E_min (t = {br[-1]['t']:.1e}) = {Emin:.6f}  [note : -2,75470]  ; E(t=3e-5) = {[b['E'] for b in br if abs(b['t']-3e-5)/3e-5<0.2][:1]}")
# état E = 1,5
Ecible = 1.5
st = g.etat_excès(br, 30.0, (Ecible - Emin)/30.0)
L.append(f"E = 1,5 : t = {st['t']:.8f} [0,17705818] ; r_f = {st['rf_kpc']:.4f} kpc [131,177] ; M_c/M = {st['Mc_frac']:.6f} [0,363951] ; excès = {(1.5-Emin)/30:.5f} [0,14182]")
L.append(f"V_c(300 kpc) = {g.Vc_bvp(st['sol'], 300.0)[0]:.2f} km/s [139,1] ; V_loi(300) = {g.Vloi(300.0)[0]:.2f} [202,4]")
# seuil r_f = 300 kpc
ts = np.array([b['t'] for b in br]); rfs = np.array([b['rf_kpc'] for b in br])
k = np.argmax(rfs >= 300.0)
def frf(lt):
    s = g.bvp(np.exp(lt), 30.0, guess=br[k]['sol'], tol=1e-7); return g.mesures(s, 30.0)['rf_kpc'] - 300.0
lt = brentq(frf, np.log(ts[k]), np.log(ts[k-1]), xtol=1e-10)
s = g.bvp(np.exp(lt), 30.0, guess=br[k]['sol'], tol=1e-7); m = g.mesures(s, 30.0)
L.append(f"r_f = 300 kpc : excès = {(m['E']-Emin)/30:.5f} [0,01116] ; sqrt(t) V_f = {np.sqrt(m['t'])*200:.2f} km/s [49,40] ; M_c/M = {m['Mc_frac']:.4f} [0,8501]")
# seuil d'apparition du cœur
tc = [b['t'] for b in br if b['rf_kpc'] > 0][0]
L.append(f"premier t de la branche avec un cœur : {tc:.4f} (la note donne t_c = 1,0852)")
txt = "\n".join(L); open('e1271/exemple_out.txt','w').write(txt+"\n"); print(txt)
# profil pour figure
r = np.linspace(1, 1000, 500)
np.savetxt('e1271/exemple_profil.txt', np.c_[r, g.Vc_bvp(st['sol'], r), g.Vloi(r)], header='r_kpc Vc_equilibre_kms V_loi_kms')
