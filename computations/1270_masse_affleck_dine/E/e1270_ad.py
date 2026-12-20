# Dossier 1270, calcul E : abondance d'Affleck–Dine pour |Psi|^10/M^6 et masse prédite à M_UV = M_Pl,réd
# Unités : tau = m t ; champ en R* = (m M^3)^(1/4) ; V/(m^2 R*^2) = ½(1 - c_H h^2) r^2 + r^10 + (A/3) Re(u^6), h = H/m = 1/(2 tau).
# n/s = [rho~ h^(-3/2)] (M/M_red)^(3/2) / C_s, C_s = (2 pi^2/45) g*^(1/4) (90/pi^2)^(3/4)  (g* = g*s, ère radiative).
import numpy as np, json, os
from scipy.integrate import solve_ivp

OUT = 'e1270'  # dossier de sortie relatif (results/)
os.makedirs(OUT, exist_ok=True)

def C_s(g=106.75):
    return (2*np.pi**2/45) * g**0.25 * (90/np.pi**2)**0.75

def rhs(tau, Y, cH, A):
    x, y, vx, vy = Y
    h = 1.0/(2.0*tau)
    r2 = x*x + y*y
    u = complex(x, y)
    u5 = u**5
    k = (1.0 - cH*h*h) + 10.0*r2**4
    ax = -3*h*vx - (k*x + 2*A*u5.real)
    ay = -3*h*vy - (k*y - 2*A*u5.imag)
    return [vx, vy, ax, ay]

def run(cH, A, th0, h_i=30.0, h_f=1e-3, rtol=1e-10, atol=1e-12):
    tau_i, tau_f = 1/(2*h_i), 1/(2*h_f)
    r8 = (cH*h_i**2 - 1)/10.0
    r0 = r8**0.125
    rdot = -r0/(4*tau_i)               # suivi de l'attracteur r ∝ tau^(-1/4)
    Y0 = [r0*np.cos(th0), r0*np.sin(th0), rdot*np.cos(th0), rdot*np.sin(th0)]
    sol = solve_ivp(rhs, (tau_i, tau_f), Y0, method='DOP853', args=(cH, A),
                    rtol=rtol, atol=atol, dense_output=False, t_eval=np.linspace(0.8*tau_f, tau_f, 400))
    x, y, vx, vy = sol.y
    tau = sol.t
    h = 1/(2*tau)
    r2 = x*x + y*y
    u6 = (x + 1j*y)**6
    V = 0.5*(1 - cH*h*h)*r2 + r2**5 + (A/3)*u6.real
    rho = 0.5*(vx*vx + vy*vy) + V
    q = x*vy - y*vx
    J = rho * h**(-1.5)          # constant à la fin si n ∝ a^-3
    Q = q * h**(-1.5)
    return dict(J=float(J.mean()), Jstd=float(J.std()/J.mean()), Q=float(Q.mean()), ok=sol.success)

if __name__ == '__main__' or True:
    rho_c_over_s = None
    # rho_c/s aujourd'hui : Omega_c h^2 = 0,120 ; rho_crit = 1,05368e-5 h^2 GeV/cm^3 ; s0 = 2891,2 cm^-3 (T0 = 2,7255 K)
    rho_c = 0.120 * 1.05368e-5 * 1e9   # eV/cm^3
    s0 = 2891.2
    rho_c_over_s = rho_c/s0            # eV
    cs = C_s()
    rows = []
    th_grid = (np.arange(24) + 0.5) * (np.pi/3) / 24
    for cH in (1.0, 3.0, 10.0):
        for A in (0.1, 0.3, 1.0):
            for th in th_grid:
                o = run(cH, A, th)
                K = o['J']/cs
                eps = o['Q']/o['J']
                rows.append(dict(cH=cH, A=A, th0=float(th), K=K, eps=eps, Jstd=o['Jstd'], ok=o['ok'],
                                 m_eV=rho_c_over_s/K, m_net_eV=(rho_c_over_s/(abs(eps)*K) if abs(eps) > 1e-6 else float('inf'))))
    with open(os.path.join(OUT, 'grille.json'), 'w') as f:
        json.dump(dict(rho_c_over_s_eV=rho_c_over_s, C_s=cs, rows=rows), f, indent=1)
    lines = [f"rho_c/s = {rho_c_over_s:.4f} eV ; C_s = {cs:.4f}"]
    for cH in (1.0, 3.0, 10.0):
        for A in (0.1, 0.3, 1.0):
            sub = [r for r in rows if r['cH'] == cH and r['A'] == A]
            K = np.array([r['K'] for r in sub]); m = np.array([r['m_eV'] for r in sub]); e = np.array([abs(r['eps']) for r in sub])
            lines.append(f"c_H={cH:4.1f} A={A:3.1f} | K med {np.median(K):.4f} [{K.min():.4f}, {K.max():.4f}] | m med {np.median(m):.3f} eV [{m.min():.3f}, {m.max():.3f}] | |eps| med {np.median(e):.3f} max {e.max():.3f} | Jstd max {max(r['Jstd'] for r in sub):.1e} | ok {all(r['ok'] for r in sub)}")
    allm = np.array([r['m_eV'] for r in rows])
    lines.append(f"TOUT : m de {allm.min():.3f} à {allm.max():.3f} eV, médiane {np.median(allm):.3f} eV, rapport max/min {allm.max()/allm.min():.2f}")
    txt = "\n".join(lines)
    open(os.path.join(OUT, 'grille_out.txt'), 'w').write(txt + "\n")
    print(txt)
