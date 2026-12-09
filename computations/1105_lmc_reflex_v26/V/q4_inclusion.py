# Q4 test of the missing ingredient: LMC depolarised on entering the MW domain
# (charge self-gravitating from D_entry on), law-charge inventory capped at r_ex.
import numpy as np, runpy, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path('/home/claude/gkr/dossier_1105/V/q1_retention.py')
orbit, rt_solve, tidal_den = ns['orbit'], ns['rt_solve'], ns['tidal_den']
Mtot_LMC, rest_nonpol, rest_pol = ns['Mtot_LMC'], ns['rest_nonpol'], ns['rest_pol']
for rex in [150., 250.]:
  for M200 in [1.0e12, 1.3e12]:
    sol, Menc, dens = orbit(M200)
    t = sol.t[::-1]; X = sol.y[:3].T[::-1]; V = sol.y[3:].T[::-1]
    D = np.linalg.norm(X, axis=1); L = np.linalg.norm(np.cross(X, V), axis=1)
    for rest, lab in [(rest_pol, "polarised"), (rest_nonpol, "non-pol from entry")]:
        rt = np.array([min(rt_solve(tidal_den(D[k], L[k], Menc, dens), rest), rex) for k in range(len(t))])
        M = np.minimum.accumulate(Mtot_LMC(rt)); w = 1/D**2
        for W in [1000., 2000.]:
            s = t >= -W; dt = np.gradient(t[s])
            Mi = np.sum(M[s]*w[s]*dt)/np.sum(w[s]*dt)
            Md = np.interp(t[s]-300., t, M); Mdl = np.sum(Md*w[s]*dt)/np.sum(w[s]*dt)
            print(f"r_ex={rex:.0f} M200={M200:.1e} {lab:20s} W={W:.0f}: M_now={M[-1]:.2e} M_eff={Mi:.2e}-{Mdl:.2e} -> reflex {21*Mi/1.4e11:.1f}-{25*Mdl/1.4e11:.1f} km/s")
