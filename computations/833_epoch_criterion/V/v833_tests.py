"""V-833 Part II : variables L1-L7, G1-G2 ; ranges ; single-variable tests (boxes) and pairs (points trimmed 5-95 %)."""
import sys, os, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(HERE, 'zones833.npz'))
G = 6.674e-11; CL = 2.998e8; MPC = 3.0857e22
H0 = 67.4e3 / MPC; OM, OL = 0.315, 0.685
RC0 = 3 * H0**2 / (8 * np.pi * G); RHOL = OL * RC0
E = lambda z: np.sqrt(OM * (1 + z)**3 + OL)
ZONES = ['A1', 'A2', 'P1', 'P2', 'P3', 'P4']; AZ, PZ = ZONES[:2], ZONES[2:]
mode = sys.argv[1] if len(sys.argv) > 1 else 'main'


def base(zn, v):
    x = Z[f'{zn}__{v}']
    if mode == 'rhoA2z02' and zn == 'A2' and v == 'rho_c': x = Z['A2__rho_c_var_z02']
    if mode == 'sigtot' and zn == 'A1' and v == 'sigma_c': x = Z['A1__sigma_tot']
    if mode == 'rhoder' and zn in ('P3', 'P4') and v == 'rho_c': x = Z[f'{zn}__rho_c_der']
    return np.asarray(x, float)


def var(zn, v):
    z = base(zn, 'z'); Hz = H0 * E(z); rc = base(zn, 'rho_c'); s = base(zn, 'sigma_c'); r = base(zn, 'r')
    if v == 'L1': return rc / RHOL
    if v == 'L2': return rc / (RC0 * E(z)**2)
    if v == 'L3': return rc / (OM * RC0 * (1 + z)**3)
    if v == 'L4': return base(zn, 'g_N') / (CL * Hz)
    if v == 'L5': return base(zn, 'g_b') / (CL * Hz)
    if v == 'L6': return base(zn, 'g_c') / (CL * Hz)
    if v == 'L7': return s / (Hz * r)
    if v == 'G1': return OL / E(z)**2
    if v == 'G2': return 0.5 * OM * (1 + z)**3 / E(z)**2 - OL / E(z)**2
    if v == 'rho_sig3':
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.where(s > 0, rc / np.where(s > 0, s, 1)**3, np.inf)
    if v == 'MbMc':
        if mode == 'rhob':           # variant : local ratio rho_b/rho_c of 832
            return base(zn, 'rb_rc')
        return base(zn, 'rb_rc_moy')
    return base(zn, v)


LV = ['L1', 'L2', 'L3', 'L4', 'L5', 'L6', 'L7']
OLD = ['rho_c', 'sigma_c', 'g_b', 'g_N', 'MbMc', 'Phi_c2', 'rho_sig3', 'vir']
GV = ['G1', 'G2']
ALL = LV + GV + OLD + ['z']
X = {(zn, v): var(zn, v) for zn in ZONES for v in ALL}
for zn in ZONES:
    for v in ALL: assert not np.isnan(X[(zn, v)]).any(), (zn, v)


def pct(x, p): return np.percentile(x, p, method='nearest')


def box(zn, v):
    x = X[(zn, v)]
    return (x.min(), x.max()) if zn in ('P1', 'P2') else (pct(x, 5), pct(x, 95))


def fmt(a):
    if np.isinf(a): return '∞' if a > 0 else '−∞'
    if a == 0: return '0'
    if 1e-2 <= abs(a) < 1e4: return f'{a:.3g}'
    return f'{a:.2e}'


print(f"### mode = {mode}\n\n| variable | " + " | ".join(ZONES) + " |\n|---|" + "---|" * 6)
for v in ALL:
    print(f"| {v} | " + " | ".join(f"{fmt(box(zn, v)[0])} – {fmt(box(zn, v)[1])}" for zn in ZONES) + " |")

print("\n## One variable (boxes 5–95 %, P1 P2 complete)")
for v in ALL:
    amin = min(box(z, v)[0] for z in AZ); amax = max(box(z, v)[1] for z in AZ)
    pmin = min(box(z, v)[0] for z in PZ); pmax = max(box(z, v)[1] for z in PZ)
    if amax < pmin: r = f"SEPARATES (A ≤ {fmt(amax)} < {fmt(pmin)} ≤ P)"
    elif pmax < amin: r = f"SEPARATES (P ≤ {fmt(pmax)} < {fmt(amin)} ≤ A)"
    else: r = f"non (A : {fmt(amin)}–{fmt(amax)} ; P : {fmt(pmin)}–{fmt(pmax)})"
    print(f"  {v:9s}: {r}")


def trimmed(u, v):
    out = {}
    for zn in ZONES:
        a, b = X[(zn, u)], X[(zn, v)]
        if zn in ('P1', 'P2'): m = np.ones(len(a), bool)
        else:
            m = (a >= pct(a, 5)) & (a <= pct(a, 95)) & (b >= pct(b, 5)) & (b <= pct(b, 95))
        out[zn] = (a[m], b[m])
    return out


NX = 800


def pair_test(u, v):
    T = trimmed(u, v)
    lab = np.concatenate([[k] * len(T[zn][0]) for k, zn in enumerate(ZONES)])
    U = np.concatenate([T[zn][0] for zn in ZONES]); V = np.concatenate([T[zn][1] for zn in ZONES])
    isP = lab >= 2; NA, NP = (~isP).sum(), isP.sum()
    nz = np.array([(lab == k).sum() for k in range(6)])
    best = None; zero = []; bestf = None
    for s1, s2 in itertools.product([1, -1], [1, -1]):
        su, sv = s1 * U, s2 * V
        for Iin in (True, False):   # True : P in the region AND (A by OR) ; False : A in the region AND
            I = isP if Iin else ~isP
            # exact zero-error test
            xs, ys = su[I].min(), sv[I].min()
            nbad = ((su >= xs) & (sv >= ys) & ~I).sum()
            if nbad == 0: zero.append((s1, s2, Iin, xs, ys))
            # min of errors : candidate x thresholds, exact y thresholds by cumsum
            uq = np.unique(su)
            cx = uq if len(uq) <= NX else np.unique(np.quantile(uq, np.linspace(0, 1, NX), method='nearest'))
            order = np.argsort(-sv, kind='stable'); svs = sv[order]
            # bounds of groups of equal values in v (threshold y = value, inclusive)
            for x in cx:
                inx = (su >= x)[order]
                ci = np.cumsum(inx & I[order]); co = np.cumsum(inx & ~I[order])
                # threshold y = svs[j] inclusive : take the last index of each group of equal values
                last = np.r_[svs[1:] != svs[:-1], True]
                ci_, co_ = ci[last], co[last]
                NI = I.sum()
                err = (NI - ci_) + co_
                # y = +inf (empty region) : err = NI
                j = np.argmin(err)
                if err[j] < NI and (best is None or err[j] < best[0]):
                    best = (int(err[j]), s1, s2, Iin, x, svs[last][j])
                if best is None or NI < best[0]:
                    best = (int(NI), s1, s2, Iin, x, np.inf)
                # max per zone of the misclassified fraction
                lo_ = lab[order]; fr = np.zeros(last.sum())
                for k in range(6):
                    ck = np.cumsum(inx & (lo_ == k))[last]
                    inI = (k >= 2) == Iin
                    fk = (nz[k] - ck) / nz[k] if inI else ck / nz[k]
                    fr = np.maximum(fr, fk)
                jf = np.argmin(fr)
                if bestf is None or fr[jf] < bestf[0]:
                    bestf = (fr[jf], s1, s2, Iin, x, svs[last][jf])
    # detail per zone of the best rule
    e, s1, s2, Iin, x, y = best
    inside = (s1 * U >= x) & (s2 * V >= y)
    predP = inside if Iin else ~inside
    mis = predP != isP
    det = {ZONES[k]: (int(mis[lab == k].sum()), int(nz[k])) for k in range(6)}
    return zero, best, det, bestf


def box_pair(u, v):
    for s1, s2 in itertools.product([1, -1], [1, -1]):
        for I, O in [(PZ, AZ), (AZ, PZ)]:
            def lo(z, w, s): a, b = box(z, w); return a if s > 0 else -b
            def hi(z, w, s): a, b = box(z, w); return b if s > 0 else -a
            xs = min(lo(z, u, s1) for z in I); ys = min(lo(z, v, s2) for z in I)
            if all((hi(z, u, s1) < xs) or (hi(z, v, s2) < ys) for z in O): return True
    return False


def rule_txt(s1, s2, Iin, x, y, u, v):
    c1 = f"{u} {'≥' if s1 > 0 else '≤'} {fmt(s1 * x)}"; c2 = f"{v} {'≥' if s2 > 0 else '≤'} {fmt(s2 * y)}"
    if Iin: return f"P si ({c1} AND {c2})"
    n1 = f"{u} {'<' if s1 > 0 else '>'} {fmt(s1 * x)}"; n2 = f"{v} {'<' if s2 > 0 else '>'} {fmt(s2 * y)}"
    return f"P si ({n1} OR {n2})"


LOC = LV + OLD
fam = [('local (L1–L7 and local 832)', list(itertools.combinations(LOC, 2))),
       ('clocks (G1, G2 with one local)', [(g, l) for g in GV for l in LOC] + [('G1', 'G2')]),
       ('reference : raw z with one local', [('z', l) for l in LOC])]
res = {}
for nom, pairs in fam:
    print(f"\n## Paires {nom} — points trimmed 5–95 % (A1, A2, P3, P4), complete (P1, P2)")
    rows = []
    for u, v in pairs:
        zero, best, det, bestf = pair_test(u, v)
        rows.append((best[0], u, v, zero, best, det, bestf, box_pair(u, v)))
        res[(u, v)] = (zero, best, det)
    rows.sort(key=lambda r: r[0])
    for e, u, v, zero, best, det, bestf, bx in rows:
        tag = "SEPARATES" if zero else "non   "
        d = " ".join(f"{k}:{a}/{b}" for k, a, b in [(k, *det[k]) for k in ZONES])
        print(f"  {tag} ({u}, {v}) : min misclassified = {e}  [{d}]  rule : {rule_txt(*best[1:], u, v)} ; boxes : {'separates' if bx else 'non'} ; max frac/zone ={bestf[0]:.3f} ({rule_txt(*bestf[1:], u, v)})")
        for s1, s2, Iin, xs, ys in zero:
            print(f"        exact rule : {rule_txt(s1, s2, Iin, xs, ys, u, v)}")
np.save(os.path.join(HERE, f'res_{mode}.npy'), np.array([(k, v[1][0], len(v[0]) > 0) for k, v in res.items()], dtype=object), allow_pickle=True)
