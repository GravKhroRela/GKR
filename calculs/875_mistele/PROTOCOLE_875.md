# Protocole 875 — Vitesses circulaires de lentille (Mistele et al. 2024, table 1, fournie par l'auteur), fixé avant calcul
Données : untrusted/donnees_web/mistele24_table1_mrt.txt ; échantillons All, LTG, ETG ; 4 tranches de M_b (bornes 9,0/10,5/10,8/11,1/11,5).
Masses : log M_b = 10,2 / 10,65 / 10,95 / 11,25 (centres de tranche) ; log M* = 10,2 / 10,5 / 10,85 / 11,1 (valeurs de Mistele pour leurs NFW).
Modèles (baryons ponctuels, V_c = sqrt(G M(<R)/R), sans terme à deux halos) :
 LOI ; ΛCDM = M_b + f_c NFW (Kravtsov 2018) ; v4 = loi jusqu'au bord α(M) R200 (α = 0,22/0,41/0,56 à 10^10,5/10^11,5/10^12, constant au-delà),
 puis M_e + dépôt + f_c[NFW(r) − NFW(R_e)] ; v3 = idem avec bord 1,54 R200.
χ² diagonal, σ² = stat² + syst² (covariances non publiées). Deux domaines : R ≤ 300 kpc (isolement sûr) ; R ≤ 1 Mpc.
Critère : v4 compatible si χ²(v4) − χ²(loi) ≤ +4 par échantillon sur R ≤ 300 kpc. Information : ≤ 1 Mpc ; ETG contre LTG.
Réserve : sans covariance, les χ² absolus sont indicatifs ; seules les différences entre modèles comptent.

# Partie B (ajoutée après A, avant calcul) — terme d'environnement (deux halos) de Mistele 2024, annexe, éq. (B2)
g_e(R) = (4G/R) b_e ρ̄_m0 (1+z)/(2π) ∫ dk P_lin(k, z) [sin x/x − cos x], x = k (1+z) R, z = 0,2 ; b_e = 0,3 / 0,57 / 0,95 / 1,25
par tranche (calibration de Mistele sur les simulations de Wang 2016). V_c² = V_modèle² + g_e R, pour TOUS les modèles. Mêmes mesures et critère.
Variante : b_e × 10^{±0,1}.
