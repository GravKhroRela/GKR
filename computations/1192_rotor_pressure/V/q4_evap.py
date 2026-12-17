"""Q4 add-on: evaporation of the Maxwellian tail (v > v_esc) at sigma^2 = Theta,
refilled by the thermostat each tau_th: t_evap ~ tau_th / f_ev.
Theta = local candidate at r_1/2 (median over 6 directions) and host value."""
import numpy as np
from scipy.special import erfc
from q4_satellites import load, report, G, A0

def f_ev(x):   # fraction of a 3D Maxwellian with |v| > x sigma
    return erfc(x / np.sqrt(2)) + np.sqrt(2 / np.pi) * x * np.exp(-x * x / 2)

for Vh in [200.0, 173.27]:
    Mh = Vh**4 / (G * A0)
    print(f"\nhost V_f = {Vh}:  name, D, Theta_loc/sigma_obs^2, v_esc/sqrt(Theta_loc), f_ev, t_evap/tau_th | host: f_ev")
    for d in load():
        for D, tag in [(d["dGC"], ""), (d["rperi"], "@peri")]:
            o = report(d["nom"] + tag, 10 ** d["logMs"], d["rh_sph"] / 1000, d["sig"], D, Vh, Mh)
            th = o["f_unb_loc"] * o["vesc"]**2 / 3          # median Theta_loc
            x = o["vesc"] / np.sqrt(th)
            xh = o["vesc"] / o["sig_h"]
            print(f"  {o['name']:15s} {D:6.1f}  {th/o['sig']**2:7.2f}  {x:5.2f}  {f_ev(x):.3f}  {1/f_ev(x):7.1f} | {f_ev(xh):.3f}")
