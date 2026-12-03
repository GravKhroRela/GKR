import sys; sys.argv=['x']
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(open('calculs/841_croisement_couches/V/v841.py').read().split('# ======================= PARTIE C')[0])
exec(open('calculs/841_croisement_couches/V/v841.py').read().split('# ======================= PARTIE C')[1].split('ZG = [0')[0].split('\n',1)[1])
r = []
eb, ws, *_ = ebar(0.0, Mmin=10**10.5, Mmax=1e13, step=1); r.append(f"controle 839 : ebar(z=0, Gam=1,5, 10^10,5-10^13) = {eb:+.4f} (V/839 : +0,106)")
for lo, hi in [(8, 9), (9, 10), (10, 10.5), (10.5, 11.5), (11.5, 12.5), (12.5, 13.0)]:
    row = []
    for z in (0, 0.5, 1, 2, 3):
        Mt = min(10**hi, Mdeg(z)); e2, w2, *_ = ebar(z, Mmin=10**lo, Mmax=Mt, step=1); row.append(f"z={z}: {e2:+.4f}")
    r.append(f"contribution [{lo},{hi}] : " + "  ".join(row))
txt = '\n'.join(r); print(txt)
open('calculs/841_croisement_couches/V/controle.out', 'w').write(txt + '\n')
