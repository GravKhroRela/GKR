# v1271_lens.py -- donnees KiDS-1000 (Brouwer+2021 fig. 3) et calcul de Delta Sigma (V, dossier 1271)
import numpy as np
import v1271_core as C

v_BDIR = '/home/claude/gkr/data/astro/content/06_lensing_brouwer_mistele/brouwer/'
v_pc = C.v_kpc / 1e3
v_RHO_UNIT = C.v_Msun / v_pc ** 3   # kg/m^3 par Msun/pc^3

def v_load_kids(Rmax=1.5):
    R = None; D = []; E = []
    for i in range(1, 5):
        a = np.loadtxt(v_BDIR + 'Fig-3_Lensing-rotation-curves_Massbin-%d.txt' % i)
        R = a[:, 0]
        D.append(a[:, 1] / a[:, 4]); E.append(a[:, 3] / a[:, 4])
    c = np.loadtxt(v_BDIR + 'Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt')
    bins = np.array([8.5, 10.3, 10.6, 10.8])
    nR = len(R)
    cov = np.zeros((4 * nR, 4 * nR))
    for row in c:
        m = np.argmin(abs(bins - row[0])); n = np.argmin(abs(bins - row[1]))
        i = np.argmin(abs(R - row[2])); j = np.argmin(abs(R - row[3]))
        cov[m * nR + i, n * nR + j] = row[4] / row[6]
    sel = R <= Rmax
    idx = np.concatenate([np.where(sel)[0] + k * nR for k in range(4)])
    data = np.concatenate(D)[idx]
    covs = cov[np.ix_(idx, idx)]
    return dict(R=R[sel], data=data, cov=covs, icov=np.linalg.inv(covs), nR=sel.sum(),
                err_diag=np.sqrt(np.diag(covs)), err_file=np.concatenate(E)[idx])

def v_chi2(model, K):
    r = K['data'] - model
    return float(r @ K['icov'] @ r)

def v_dsig_shells(r_edges_pc, rho_msun_pc3, Rpc):
    """Delta Sigma [Msun/pc^2] d'une suite de coquilles homogenes (bords r_edges, densites rho)."""
    r1 = r_edges_pc[:-1][:, None]; r2 = r_edges_pc[1:][:, None]; rho = rho_msun_pc3[:, None]
    R = np.atleast_1d(Rpc)[None, :]
    def Vin(r):  # volume de la sphere r dans le cylindre R
        return (4 * np.pi / 3) * (r ** 3 - np.where(r > R, (np.maximum(r * r - R * R, 0)) ** 1.5, 0.0))
    Mcyl = np.sum(rho * (Vin(r2) - Vin(r1)), axis=0)
    s2 = np.sqrt(np.maximum(r2 * r2 - R * R, 0)); s1 = np.sqrt(np.maximum(r1 * r1 - R * R, 0))
    Sig = np.sum(2 * rho * (s2 - s1), axis=0)
    return Mcyl / (np.pi * R[0] ** 2) - Sig, Sig, Mcyl

def v_dsig_plummer(Mb_sun, a_pc, Rpc):
    R = np.atleast_1d(Rpc)
    return Mb_sun * R ** 2 / (np.pi * (R ** 2 + a_pc ** 2) ** 2)

def v_dsig_law_point(logMb, Rpc, nsh=6000):
    """Loi algebrique sans bord, baryons ponctuels : M(<r) = r^2 (g_b + a0 F^-1(g_b/a0))/G."""
    Mb = 10 ** logMb * C.v_Msun
    re = np.concatenate([[0.0], np.geomspace(1e-1, 1e10, nsh)])  # pc
    rm = re * v_pc
    gb = np.where(rm > 0, C.v_G * Mb / np.maximum(rm, 1e-30) ** 2, 0)
    q = np.zeros_like(rm)
    q[1:] = C.v_a0 * C.v_Finv(gb[1:] / C.v_a0)
    Mq = rm ** 2 * q / C.v_G   # kg
    dM = np.diff(Mq) / C.v_Msun
    vol = (4 * np.pi / 3) * np.diff(re ** 3)
    rho = dM / vol
    ds, _, _ = v_dsig_shells(re, rho, Rpc)
    return ds + 10 ** logMb / (np.pi * np.atleast_1d(Rpc) ** 2)

def v_dsig_model(o, P, G, Rpc, a_pl_kpc=5.0):
    """Delta Sigma du profil d'equilibre (charge confinee a R, rien au-dela) + baryons de Plummer."""
    re = G['x'] * P['rM'] / v_pc   # pc
    rho = C.v_a0 * o['d'] / (4 * np.pi * C.v_G * P['rM']) / v_RHO_UNIT
    ds, _, _ = v_dsig_shells(re, rho, Rpc)
    return ds + v_dsig_plummer(P['Mb_sun'], a_pl_kpc * 1e3, Rpc)
