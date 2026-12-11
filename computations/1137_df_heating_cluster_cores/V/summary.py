"""Dossier 1137 (V): summary table of all runs (final snapshot) + satellite fates."""
import sys
import os
import json
import numpy as np
sys.path.insert(0, '.')
from analyse import measure, read_snap
from setup import TU

RUNS = sys.argv[1:] or ['nosat', 'nosat_ic2', 'ref_law', 'ref_law_s11', 'a_none', 'a_none_s11', 'b_nfw',
                        'b_nfw_s11', 'fex09_law', 'm04_law']


def fates(run):
    meta = json.load(open(os.path.join(run, 'meta.json')))
    ns = len(meta['sats'])
    if ns == 0:
        return ''
    L = [l.split() for l in open(os.path.join(run, 'out_sat.txt'))]
    L = [l for l in L if len(l) == 1 + 5 * ns]
    d = np.array(L, float)
    s = []
    for j, sm in enumerate(meta['sats']):
        c = 1 + 5 * j
        act = d[:, c] > 0
        if not act.any():
            s.append(f"{sm['M']:.1e}:inactive")
            continue
        last = d[-1]
        R, rt, Ms_, Mc_ = last[c + 1:c + 5]
        if Ms_ < 1e6:
            # time of disruption
            k = np.where(act & (d[:, c + 3] < 1e6))[0][0]
            Rd = d[k - 1, c + 1]
            s.append(f"{sm['M']:.1e}(t0={sm['ts_Gyr']:.1f}): disrupted t={d[k, 0] * TU:.2f} Gyr at R={Rd:.0f}")
        else:
            s.append(f"{sm['M']:.1e}(t0={sm['ts_Gyr']:.1f}): bound R={R:.0f} rt={rt:.1f} M*={Ms_:.2g} Mch={Mc_:.2g}")
    return '; '.join(s)


def main():
    rows = []
    for run in RUNS:
        if not os.path.exists(os.path.join(run, 'out_snap03.bin')):
            continue
        meta = json.load(open(os.path.join(run, 'meta.json')))
        d0 = measure(run, 0)
        d = measure(run, 3)
        fexM = meta['p']['fex'] * meta['p']['Ms']
        Macc_in = sum(1 for _ in [])  # placeholder
        rows.append((run, d0, d, fexM))
        print(f"{run:12s} beta {d0['beta']:.3f}->{d['beta']:.3f}+-{d['ebeta']:.3f} | loc5-20 {d0['beta_loc']:.3f}->{d['beta_loc']:.3f}"
              f" | logrc {d0['logrc']:.2f}->{d['logrc']:.2f} | gtot {d0['gtot']:.3f}->{d['gtot']:.3f} (sim* {d['gtot_simstars']:.3f})"
              f" | Mch(<10) {d0['Mch10']:.3g}->{d['Mch10']:.3g} | M*acc tot {d['Mstacc']:.3g} (fexM* {fexM:.3g}), <20kpc {d['Mstacc20']:.3g}"
              f" = {d['Mstacc20'] / fexM:.2f} fexM*")
        print('   ', fates(run))
        for i in (1, 2):
            di = measure(run, i)
            print(f"    snap{i} t={di['t']:.2f} beta={di['beta']:.3f} loc={di['beta_loc']:.3f} logrc={di['logrc']:.2f} gtot={di['gtot']:.3f}")


if __name__ == '__main__':
    main()
