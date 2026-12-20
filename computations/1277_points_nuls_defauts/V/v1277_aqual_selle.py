# v1277_aqual_selle.py -- V, dossier 1277
# Point-selle de deux masses ponctuelles en regime profond (champ de la loi sans cohesion).
# Equation (dans le vide, kappa = 0) : div( V'(|q|) qhat ) = div g_b,  V'(p) ~ p^2/a0
#   => div( |q| q ) = a0 div g_N   (forme AQUAL profonde pour q = -grad phi)
# Unites : G = 1, a0 = 1, M1 + M2 = 1, D = 1. Probleme sans echelle : resultat ne depend que de M2/M1.
# Volumes finis axisymetriques (R, z), grille fine pres des masses puis geometrique jusqu'a ~300 D.
# Bord exterieur : flux |q|q.n = a0 g_N.n (terme de rotationnel suppose nul au bord, erreur O(D/r)).
# Iteration de Picard sur m = |grad phi| (moyenne geometrique pour la relaxation).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time

def faces_grid(h, half_fine, rmax, growth, sym=True, zero_start=False):
    if zero_start:
        f = np.arange(0, int(round(half_fine / h)) + 1) * h
        x = f[-1]; dx = h; ext = []
        while x < rmax:
            dx *= growth; x += dx; ext.append(x)
        return np.concatenate([f, ext])
    n = int(round(half_fine / h))
    f = (np.arange(-n, n + 2) - 0.5) * h          # centres sur multiples de h
    x = f[-1]; dx = h; ext = []
    while x < rmax:
        dx *= growth; x += dx; ext.append(x)
    ext = np.array(ext)
    return np.concatenate([-ext[::-1] + (f[0] + f[-1]) * 0, f, ext]) if False else np.concatenate([f[0] - (ext - f[-1])[::-1], f, ext])

def gN(R, z, masses):
    gR = np.zeros_like(R, dtype=float); gz = np.zeros_like(R, dtype=float)
    for M, zm in masses:
        dz = z - zm; r3 = (R**2 + dz**2) ** 1.5
        gR -= M * R / r3; gz -= M * dz / r3
    return gR, gz

def solve(ratio, h=0.01, rmax=300.0, growth=1.08, niter=80, verbose=True):
    M1 = 1.0 / (1 + ratio); M2 = ratio / (1 + ratio)
    zA, zB = -0.5, 0.5
    masses = [(M1, zA), (M2, zB)]
    Rf = faces_grid(h, 1.0, rmax, growth, zero_start=True)
    zf = faces_grid(h, 1.0, rmax, growth)
    Rc = 0.5 * (Rf[1:] + Rf[:-1]); zc = 0.5 * (zf[1:] + zf[:-1])
    nR, nz = len(Rc), len(zc); N = nR * nz
    dR = np.diff(Rf); dz = np.diff(zf)
    idx = lambda i, j: i * nz + j
    # aires
    AR = 2 * np.pi * Rf[1:-1][:, None] * dz[None, :]          # faces radiales internes (nR-1, nz)
    Az = np.pi * (Rf[1:]**2 - Rf[:-1]**2)[:, None] * np.ones((1, nz - 1))  # faces z internes (nR, nz-1)
    dRc = np.diff(Rc)[:, None]; dzc = np.diff(zc)[None, :]
    # source : -a0 * somme sur faces internes de g_N.n A (pour chaque cellule)
    gRf, _ = gN(Rf[1:-1][:, None] * np.ones((1, nz)), zc[None, :] * np.ones((nR - 1, 1)), masses)
    _, gzf = gN(Rc[:, None] * np.ones((1, nz - 1)), zf[1:-1][None, :] * np.ones((nR, 1)), masses)
    FR = gRf * AR; Fz = gzf * Az        # flux sortant de la cellule (i) vers (i+1)
    rhs = np.zeros((nR, nz))
    rhs[:-1, :] -= -FR; rhs[1:, :] -= FR   # -(flux sortant)
    rhs[:, :-1] -= -Fz * 0 + Fz; rhs[:, 1:] -= -Fz
    # attention signe : cellule i, face vers i+1, normale +R : flux sortant = +FR ; pour i+1 : -FR
    rhs = np.zeros((nR, nz))
    rhs[:-1, :] += -FR; rhs[1:, :] += FR
    rhs[:, :-1] += -Fz; rhs[:, 1:] += Fz
    # m initial : ponctuel sqrt(|gN|)
    gRa, gza = gN(Rf[1:-1][:, None] * np.ones((1, nz)), zc[None, :] * np.ones((nR - 1, 1)), masses)
    mR = np.sqrt(np.hypot(gRa, gza))
    gRb, gzb = gN(Rc[:, None] * np.ones((1, nz - 1)), zf[1:-1][None, :] * np.ones((nR, 1)), masses)
    mz = np.sqrt(np.hypot(gRb, gzb))
    I = np.arange(N).reshape(nR, nz)
    pin = idx(nR - 1, nz // 2)
    phi = None
    for it in range(niter):
        cR = mR * AR / dRc; cz = mz * Az / dzc
        rows = []; cols = []; vals = []
        def add(a, b, c):
            rows.append(a.ravel()); cols.append(b.ravel()); vals.append(c.ravel())
        # radial couplings
        a = I[:-1, :]; b = I[1:, :]
        add(a, b, cR); add(b, a, cR); add(a, a, -cR); add(b, b, -cR)
        a = I[:, :-1]; b = I[:, 1:]
        add(a, b, cz); add(b, a, cz); add(a, a, -cz); add(b, b, -cz)
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
        A = A.tolil(); A[pin, :] = 0; A[pin, pin] = 1.0; A = A.tocsr()
        b_ = rhs.ravel().copy(); b_[pin] = 0.0
        phi = spl.spsolve(A, b_).reshape(nR, nz)
        # gradients
        gr = np.gradient(phi, Rc, axis=0); gz_ = np.gradient(phi, zc, axis=1)
        nRn = (phi[1:, :] - phi[:-1, :]) / dRc; tR = 0.5 * (gz_[1:, :] + gz_[:-1, :])
        nzn = (phi[:, 1:] - phi[:, :-1]) / dzc; tz = 0.5 * (gr[:, 1:] + gr[:, :-1])
        mRn = np.maximum(np.hypot(nRn, tR), 1e-12); mzn = np.maximum(np.hypot(nzn, tz), 1e-12)
        fine = (Rc[:-1] < 1.0)[:, None] & (np.abs(zc) < 1.0)[None, :]
        ch = np.max(np.abs(np.log(mRn / mR))[fine])
        mR = np.sqrt(mR * mRn); mz = np.sqrt(mz * mzn)
        if verbose and (it % 10 == 0 or it == niter - 1):
            print(f"  it {it:3d}  max|dln m| (zone fine) = {ch:.2e}", flush=True)
    # analyse sur l'axe (premiere colonne R = h/2) et pres de l'axe
    qR = -np.gradient(phi, Rc, axis=0); qz = -np.gradient(phi, zc, axis=1)
    qm = np.hypot(qR, qz); uR = qm * qR; uz = qm * qz
    zN = zA + 1.0 / (1 + np.sqrt(M2 / M1))
    d1 = zN - zA; d2 = zB - zN
    lamN = M1 / d1**3 + M2 / d2**3        # T = lam diag(-1,-1,2)
    if globals().get('RETURN_FIELDS', False) and ratio < 1e-3:
        return dict(Rc=Rc, zc=zc, uR=uR, uz=uz, masses=masses, z0=np.nan, zN=zN, lamN=lamN)
    sel = (zc > zA + 0.05) & (zc < zB - 0.05)
    zz = zc[sel]; u0 = uz[0, sel]
    k = np.where(np.sign(u0[:-1]) != np.sign(u0[1:]))[0]
    j = k[0]; z0 = zz[j] - u0[j] * (zz[j + 1] - zz[j]) / (u0[j + 1] - u0[j])
    w = np.abs(zz - z0) < 0.04
    Azz = np.polyfit(zz[w], u0[w], 1)[0]
    jj = np.argmin(np.abs(zc - z0)); win = slice(jj - 2, jj + 3)
    ARR = np.mean([np.polyfit(Rc[:5], uR[:5, c], 1)[0] for c in range(jj - 2, jj + 3)])
    # Newton
    zN = zA + 1.0 / (1 + np.sqrt(M2 / M1))
    d1 = zN - zA; d2 = zB - zN
    lamN = M1 / d1**3 + M2 / d2**3        # T = lam diag(-1,-1,2)
    # meme mesure appliquee au champ newtonien sur la grille (controle de discretisation)
    _, gzN = gN(np.full_like(zz, Rc[0]), zz, masses)
    kN = np.where(np.sign(gzN[:-1]) != np.sign(gzN[1:]))[0][0]
    zNg = zz[kN] - gzN[kN] * (zz[kN + 1] - zz[kN]) / (gzN[kN + 1] - gzN[kN])
    if globals().get('RETURN_FIELDS', False):
        return dict(Rc=Rc, zc=zc, uR=uR, uz=uz, masses=masses, z0=z0, zN=zN, lamN=lamN)
    return dict(ratio=ratio, h=h, z0=z0, zN=zN, zNgrid=zNg, d1_aqual=z0 - zA, d1_N=d1,
                Azz=Azz, ARR=ARR, twolamN=2 * lamN, fz=Azz / (2 * lamN), fR=-ARR / lamN,
                trace=Azz + 2 * ARR)

if not globals().get('NO_MAIN', False):
    out = []
    for ratio in (0.6, 0.1):
        for h in (0.02, 0.01):
            t = time.time()
            r = solve(ratio, h=h, niter=70)
            r['t'] = time.time() - t
            s = (f"M2/M1={ratio}  h={h}: zero AQUAL a d1={r['d1_aqual']:.4f} D du plus massif "
                 f"(Newton {r['d1_N']:.4f} D ; controle grille {r['zNgrid']-(-0.5):.4f}) ; "
                 f"A_zz/(2 lam_N)={r['fz']:.3f}  |A_RR|/lam_N={r['fR']:.3f}  trace/A_zz={r['trace']/r['Azz']:.3f}  "
                 f"[2lam_N={r['twolamN']:.3f} G M_tot/D^3]  ({r['t']:.0f} s)")
            print(s, flush=True); out.append(s)
    open('/home/claude/dossiers/1277_points_nuls_defauts/V/v1277_aqual_selle_out.txt', 'w').write("\n".join(out) + "\n")
