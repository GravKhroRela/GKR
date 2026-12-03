# Dossier 847 -- V (independant de E). python3 -I -B v_847.py > v_847_sortie.txt
import csv, math
G = 6.674e-11; MS = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; A0 = 1.132e-10
rows = [r for r in csv.DictReader(l for l in open('donnees/donnees_astro/dsph_847.csv') if not l.startswith('#'))]
print('V1. MOND profond, formule fermee sigma^4 = (4/81) G M a0 (isolee, toute anisotropie)')
for r in rows:
    M = 10 ** float(r['logMs']) * MS * 1.5           # M/L = 3, le plus favorable
    s = (4 / 81 * G * M * A0) ** 0.25 / 1e3
    so, se = float(r['sig']), max(float(r['sig_em']), float(r['sig_ep']))
    print(f"  {r['nom']:10s} sig(M/L=3) = {s:5.2f} ; obs = {so:5.2f}+-{se:.2f} ; ecart = {(so - s) / se:+6.1f} err ; M requise / M(M/L=2) = {(so / s) ** 4 * 1.5:6.1f}")
print('\nV2. Orbite par saute-mouton (potentiel logarithmique 200 km/s), temps depuis le dernier pericentre')
# conversion ICRS -> galactique par les poles (methode distincte de la matrice de E)
raP, deP, lNCP = math.radians(192.85948), math.radians(27.12825), math.radians(122.93192)
def gal(ra, dec):
    ra, dec = math.radians(ra), math.radians(dec)
    sb = math.sin(dec) * math.sin(deP) + math.cos(dec) * math.cos(deP) * math.cos(ra - raP)
    b = math.asin(sb)
    y = math.cos(dec) * math.sin(ra - raP); x = math.sin(dec) * math.cos(deP) - math.cos(dec) * math.sin(deP) * math.cos(ra - raP)
    return lNCP - math.atan2(y, x), b
def pm_gal(ra, dec, pmra, pmdec, eps=1e3):
    # mouvement propre galactique par difference finie de la position
    l0, b0 = gal(ra, dec)
    dt = eps
    l1, b1 = gal(ra + pmra * dt / math.cos(math.radians(dec)) / 3.6e6, dec + pmdec * dt / 3.6e6)
    dl = (l1 - l0 + math.pi) % (2 * math.pi) - math.pi
    return dl * math.cos(b0) / dt * 206264806.247, (b1 - b0) / dt * 206264806.247
K = 4.740470446; VC = 200.0; CONV = 1.0227
for r in rows:
    ra, dec, D = float(r['ra']), float(r['dec']), float(r['D'])
    l, b = gal(ra, dec); ml, mb = pm_gal(ra, dec, float(r['pmra']), float(r['pmdec']))
    vl, vb, vr = K * D * ml, K * D * mb, float(r['vlos'])
    cl, sl, cb, sb = math.cos(l), math.sin(l), math.cos(b), math.sin(b)
    x = [D * cb * cl - 8.122, D * cb * sl, D * sb + 0.0208]
    v = [vr * cb * cl - vl * sl - vb * sb * cl + 12.9, vr * cb * sl + vl * cl - vb * sb * sl + 245.6, vr * sb + vb * cb + 7.78]
    v = [c * CONV for c in v]; dt = -1e-4; t = 0.0; rs = []
    def acc(p):
        r2 = p[0] ** 2 + p[1] ** 2 + p[2] ** 2; k = -(VC * CONV) ** 2 / r2
        return [k * p[0], k * p[1], k * p[2]]
    a = acc(x)
    while t > -4.0:
        v = [v[i] + 0.5 * dt * a[i] for i in range(3)]; x = [x[i] + dt * v[i] for i in range(3)]
        a = acc(x); v = [v[i] + 0.5 * dt * a[i] for i in range(3)]; t += dt
        rs.append((t, math.sqrt(sum(c * c for c in x))))
    tp = next((-rs[i][0], rs[i][1]) for i in range(1, len(rs) - 1) if rs[i][1] < rs[i - 1][1] and rs[i][1] < rs[i + 1][1])
    rh = float(r['rh_sph']) * PC; so = float(r['sig'])
    tcr = rh / (so * 1e3) / 3.156e13
    print(f"  {r['nom']:10s} dernier pericentre il y a {tp[0]:5.2f} Gyr a {tp[1]:5.1f} kpc ; t_cr = {tcr:5.1f} Myr ; rapport = {tp[0] * 1e3 / tcr:6.0f} t_cr")
print('\nV3. Rayon de marée en MOND profond (masse effective a r_h : M_eff = M sqrt(a0/gN)) au pericentre de Pace')
for r in rows:
    M = 10 ** float(r['logMs']) * MS; rh = float(r['rh_sph']) * PC; rp = float(r['rperi']) * KPC
    gN = G * M / 2 / (1.305 * rh) ** 2; Meff = M * math.sqrt(A0 / gN)
    rt = rp * (Meff / (2 * (2e5) ** 2 * rp / G)) ** (1 / 3)
    print(f"  {r['nom']:10s} r_t/r_h = {rt / rh:5.2f}")
