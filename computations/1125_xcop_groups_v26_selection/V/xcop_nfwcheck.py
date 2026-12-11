import os, sys, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from gkr_core import NFW, RHO_CRIT0
F = '/home/claude/depot_gkr/data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv'
rows = [r for r in csv.DictReader(l for l in open(F) if not l.startswith('#'))]
for r in rows:
    z = float(r['z']); Ez2 = 0.3 * (1 + z)**3 + 0.7
    rhoc = RHO_CRIT0 * Ez2
    R200 = float(r['R200_Mpc']) * 1e3; R500 = float(r['R500_Mpc']) * 1e3; c = float(r['c200'])
    M200d = 200 * rhoc * 4 / 3 * np.pi * R200**3
    n = NFW(M200d, R200, c)
    print(f"{r['name']:8s} M200(def)/MHSE200={M200d/float(r['MHSE200'])/1e14:.3f}  NFW M(R500)/MHSE500={n.M(R500)/float(r['MHSE500'])/1e14:.3f}  "
          f"NFW R500/R500tab={n.r_delta(500, rhoc)/R500:.3f}  M500def/MHSE500={500*rhoc*4/3*np.pi*R500**3/float(r['MHSE500'])/1e14:.3f}")
