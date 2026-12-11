"""Point G: numerical convergence of N_q (d = 6, c_H = 1) against tau0, tau1."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1144/V")
from g_affleck_dine import run
import numpy as np
for tau0, tau1 in [(0.02, 300), (0.005, 300), (0.02, 1000)]:
    Nq, Nc = run(d=6, cH=1.0, theta0=np.pi / 24, tau0=tau0, tau1=tau1)
    print(f"tau0={tau0}, tau1={tau1}: N_q={Nq:.4f}, N_c/N_q={Nc/Nq:+.3f}")
