# E 1276 — cohérence de deux condensats : ordres de grandeur et critères candidats
import numpy as np
hbar = 1.054571817e-34; G = 6.674e-11; c = 2.998e8; eV = 1.602176634e-19
KPC = 3.0857e19; MSUN = 1.989e30
out = []
def P(s): out.append(s); print(s, flush=True)
kap = 0.1*KPC**2
def rho_deep(V, r):  # V en km/s, r en kpc -> kg/m^3
    return (V*1e3)**2/(4*np.pi*G*(r*KPC)**2)
for mc2 in [3.0, 2.5]:
    m = mc2*eV/c**2
    gc = 4*np.pi*G*kap*m*m
    P(f"mc² = {mc2} eV : g_c = {gc:.3e} J m³ ; longueur de diffusion a = G κ m³/ħ² = {G*kap*m**3/hbar**2:.2e} m")
    for lab, V, r in [("cœur (230 km/s, 10 kpc)", 230, 10), ("100 kpc (230 km/s)", 230, 100), ("pont VL–M31 (390 kpc des deux, 230 et 250 km/s)", None, 390)]:
        rho = rho_deep(230, r) + rho_deep(250, r) if V is None else rho_deep(V, r)
        cs = np.sqrt(4*np.pi*G*kap*rho)
        xi = hbar/(np.sqrt(2)*m*cs)
        P(f"   {lab} : ρ = {rho:.2e} kg/m³ ({rho/MSUN*KPC**3:.2e} M☉/kpc³) ; c_s = {cs:.1f} m/s ; ξ_h = ħ/(√2 m c_s) = {xi:.3e} m")
m = 3.0*eV/c**2
P("Déphasage par écart de potentiel chimique : Δμ ~ m Δ(V_f²) (ordre de grandeur des marches χ ~ m V_f²) :")
for lab, d in [("VL–M31 : Δ(V_f²) = 250² − 230²", 250**2-230**2), ("Grande Ourse : Δ(V_f²) ~ 150²", 150**2), ("VL–Grand Nuage : Δ(V_f²) = 230² − 90²", 230**2-90**2)]:
    dmu = m*d*1e6
    P(f"   {lab} km²/s² : Δμ/ħ = {dmu/hbar:.2e} s⁻¹ (période de déphasage {2*np.pi*hbar/dmu:.1e} s)")
P("Couplage Josephson d'un pont condensé (forme hydrodynamique : énergie de phase (ħ²/m) n_pont A/L) :")
for lab, n_r, A, L in [("VL–M31 : pont à 390 kpc, section π(200 kpc)², longueur 300 kpc", 390, np.pi*(200*KPC)**2, 300*KPC)]:
    rho = rho_deep(230, n_r) + rho_deep(250, n_r); n = rho/m
    EJ = hbar**2/m*n*A/L
    P(f"   {lab} : E_J ~ {EJ:.2e} J = {EJ/eV:.2e} eV ; E_J/ħ = {EJ/hbar:.2e} s⁻¹")
    dmu = m*(250**2-230**2)*1e6
    P(f"   rapport E_J/Δμ = {EJ/dmu:.2e} : verrouillage possible au sens Josephson, MAIS la vitesse de phase nécessaire au transfert est limitée par c_s :")
    # courant nécessaire pour égaliser : la vitesse de superfluide v_s = (ħ/m)∇φ doit rester < c_s
    cs = np.sqrt(4*np.pi*G*kap*rho)
    P(f"   c_s au pont = {cs:.2f} m/s ; vitesses relatives : VL–M31 110 km/s, Grande Ourse ~150 km/s, Grand Nuage 320 km/s : rapports v/c_s = {110e3/cs:.1e}, {150e3/cs:.1e}, {320e3/np.sqrt(4*np.pi*G*kap*rho_deep(230,50)):.1e}")
P("Rayons de domination locale (densités profondes ρ ∝ V_f²/r², égalité à r_dom = d V_s/(V_h + V_s)) :")
for lab, Vh, Vs, d in [("VL–M31", 230, 250, 780), ("Grande Ourse, voisin à 300 kpc", 150, 150, 300), ("VL–Grand Nuage", 230, 90, 50)]:
    rdom = d*Vs/(Vh+Vs)
    P(f"   {lab} : le petit système domine jusqu'à {rdom:.0f} kpc de son centre")
# r_f locale (formule v28) pour situer : r_f ∝ V^(-1/2) ; 3 eV : 320 kpc à 300 km/s
for V in [90, 150, 230, 250]:
    rf = 320*(300/V)**0.5
    P(f"   r_f (formule locale, 3 eV) pour V_f = {V} km/s : {rf:.0f} kpc")
open("/home/claude/dossiers/1276_coherence_condensats/E/e1276_out.txt", "w").write("\n".join(out) + "\n")
