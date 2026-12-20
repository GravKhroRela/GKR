"""1247 / V - v4: assemble table_Ku.csv (one line per object and per constraint).
Numbers are transcribed from v1_dwarfs_out.txt, v2_satellites_out.txt, v3_forms_out.txt (this folder) and from the
reports 1237/1240 (marked 'reprise'). The candidate column is recomputed here from q/a0 with lib1247.keff.
Run: python3 -I v4_table.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1247/V')
import csv
from lib1247 import keff, A0

INF = float('inf')
# objet, type, M_b, V, lieu decisif, q/a0 (min,max), contrainte, k (min,max), mecanisme, statut, reference, nature
R = [
 ('Fond cosmique', 'fond homogène', '', '', 'fond (q = 0)', (0, 0), 'aucune', ('', ''),
  'sélection : la pénalité dépasse la chaleur latente (×7,9) sans K_u ; non-percolation : filaments de 3–7 Mpc ≫ ℓ', 'D',
  'v27 « Fond cosmologique » ; V_1237 Q3', 'données'),
 ('Aquarius (DDO 210)', 'naine irrégulière isolée', '4,4e6', 'V_max 17,8±9,5 ; σ* 7,8', 'mode de Hardy, r ≈ 2,4 kpc', (0.026, 0.046),
  '≤', (0.42, 0.62), 'Hardy : polarisée seulement si k < k_crit (0,42 profil de Read ; 0,58–0,62 charge de la loi)', 'C, N',
  'Read+2019 ; Read+2017 tab. 2 ; Kirby+2017 tab. 4 ; v1_dwarfs', 'données (préférence, non exigence)'),
 ('Aquarius (DDO 210)', 'naine irrégulière isolée', '4,4e6', 'V_max 17,8±9,5', 'mode de Hardy', (0.026, 0.046),
  '≥', (0.42, 0.42), 'lecture v27 : poussière isolée (Hardy) ; demande k ≥ 0,42 ; non préférée par Read+2019', 'Ca',
  'v27 « Satellites et petites naines » ; V_1237 Q1', 'lecture alternative'),
 ('CVnIdwA', 'naine irrégulière isolée', '6,8e7', 'V_max 22,4±3,9', 'mode de Hardy, r ≈ 3,5 kpc', (0.032, 0.054),
  '≤', (0.75, 0.75), 'Hardy : polarisée seulement si k < 0,75 (profil de Read)', 'C, N',
  'Read+2019 ; Read+2017 ; v1_dwarfs', 'données (préférence, non exigence)'),
 ('WLM, DDO 52, 87, 154, 168, NGC 2366', 'irrégulières isolées (Read+2019)', '1e8–1,8e9', 'V_max 35–46', 'mode de Hardy, r ≈ 6–11 kpc',
  (0.051, 0.068), '≤', (2.2, 3.7), 'Hardy : polarisées pour tout k < 2,2 ; ne contraignent pas k ≤ 1', 'N',
  'Read+2019 ; v1_dwarfs', 'données'),
 ('Leo A', 'naine irrégulière isolée', '1,3e7', 'σ* 9,0', 'mode de Hardy (charge de la loi)', (0.019, 0.027), '≤', (0.96, 1.06),
  'Hardy si polarisée ; la loi surestime σ (gaz mal placé) : ne contraint pas', 'C, I', 'Kirby+2017 ; V_1237 C ; v1_dwarfs', 'conditionnel'),
 ('Sag DIG', 'naine irrégulière isolée', '1,3e7', 'σ* 9,4', 'mode de Hardy (charge de la loi)', (0.023, 0.029), '≤', (1.0, 1.07),
  'Hardy si polarisée ; ne contraint pas k ≤ 1', 'C', 'Kirby+2017 ; v1_dwarfs', 'conditionnel'),
 ('Pegasus dIrr (DDO 216), UGC 4879', 'naines isolées', '2,0e7 / 1,5e7', 'σ* 12,3 / 9,6', 'mode de Hardy (charge de la loi)', (0.022, 0.031),
  '≤', (1.1, 1.3), 'Hardy si polarisées ; ne contraignent pas k ≤ 1 (DDO 216 écartée par Read+2017 : hors d’équilibre)', 'C',
  'LVDB (dépôt) ; Read+2017 ; v1_dwarfs', 'conditionnel'),
 ('IC 1613', 'naine irrégulière isolée', '2,7e8', 'σ* 10,8', 'mode de Hardy (charge de la loi)', (0.041, 0.073), '≤', (4.3, 5.0),
  'Hardy : polarisable pour tout k utile ; ne contraint pas', 'C', 'LVDB (dépôt) ; v1_dwarfs', 'données'),
 ('NGC 6822', 'naine irrégulière isolée', '5,9e8', 'V 58 à 5,8 kpc', 'mode de Hardy (charge de la loi)', (0.049, 0.057), '≤', (6.1, 6.4),
  'Hardy : polarisable pour tout k utile ; ne contraint pas', 'C', 'Namumba+2017 ; v1_dwarfs', 'données'),
 ('Leo T', 'naine isolée ou satellite lointain (409 kpc)', '7,5e5', 'σ* 7,07 (+1,29 −1,12)', 'mode de Hardy, r ≈ 2,4 kpc', (0.010, 0.014),
  '≤', (0.24, 0.26), 'si polarisée (σ 1,5 erreur au-dessus de la loi : non exigé)', 'C, I', 'Vaz+2023 ; v1_dwarfs', 'conditionnel'),
 ('Leo T', 'naine isolée ou satellite lointain (409 kpc)', '7,5e5', 'σ* 7,07', 'mode de Hardy (halo hérité à cœur)', (0.012, 0.020),
  '≥', (0.24, 0.49), 'si poussière ET hors de tout domaine hôte (Hardy) ; dans le domaine de la Voie lactée : aucune', 'Ca, I',
  'Vaz+2023 ; v2_satellites D', 'conditionnel'),
 ('Phoenix', 'naine de transition isolée (~415 kpc, de mémoire)', '1,7e6', 'σ* 9,3', 'mode de Hardy (halo hérité à cœur)', (0.015, 0.024),
  '≥', (0.41, 0.83), 'σ 3,7 erreurs au-dessus de la loi → poussière ; si hors du domaine de la Voie lactée : Hardy', 'Ca, I',
  'LVDB (dépôt) ; V_1237 C ; v2_satellites D', 'conditionnel'),
 ('Tucana, Antlia B, Cetus', 'naines isolées sans gaz/peu de gaz', '1,1e6–5,1e6', 'σ* 6,2–8,3', 'mode de Hardy (charge de la loi)',
  (0.012, 0.020), '≤', (0.29, 0.65), 'si polarisées (loi à moins de 2 erreurs, poussière non testée) : Tucana 0,29–0,31 ; Antlia B 0,38–0,39 ; Cetus 0,62',
  'C, I', 'LVDB (dépôt) ; V_1237 C ; v1_dwarfs', 'conditionnel'),
 ('UGC 7577, CamB', 'naines SPARC (Q = 2)', '8,1e7 / 5,4e7 (Υ = 0,5)', 'V 16–17 (dernier point)', 'mode de Hardy, r ≈ 6–7 kpc', (0.0095, 0.012),
  'aucune', (0.47, 0.57), 'k_crit 0,47 / 0,57, mais V_obs 0,3 dex SOUS la loi (écarts −5 à −11 erreurs) : ne suivent pas la loi, ne contraignent pas',
  'N', 'Lelli+2016 (SPARC, dépôt) ; v1_dwarfs C', 'données'),
 ('D564-8, UGC 4483, autres SPARC', 'naines et spirales SPARC', '1e7–1e11', 'V_f 24–300', 'mode de Hardy', (0.02, 0.2), '≤', (1.2, 1.3),
  'Hardy : tout SPARC polarisable pour k < 1,2 ; contrainte faible', 'N', 'Lelli+2016 ; V_1103 ; v1_dwarfs C', 'données'),
 ('Grand Nuage (LMC)', 'satellite massif dans le domaine de la Voie lactée', '3,2e9', 'V_c 91,7±18,8 à 8,7 kpc', 'boule de Jacobi (r_J ≈ 19 kpc) à 49 kpc',
  (0.155, 0.33), '≥', (0.074, 0.183), 'une seule polarisation par milieu : poussière si marge s ≥ 1 ; s ∝ K ; valeur centrale 0,125', 'N, P (bord)',
  'Erkal+2019 ; vdM&K 2014 ; Pietrzyński+2019 ; V_1240 ; v2_satellites A', 'données + bord posé'),
 ('Grand Nuage (LMC)', 'idem, bord à 2 r_J', '3,2e9', 'idem', 'boule de rayon 2 r_J', (0.155, 0.33), '≥', (0.28, 0.56),
  'idem, si le domaine du satellite s’étend à 2 r_J', 'N, P', 'v2_satellites A', 'construction (bord)'),
 ('M33', 'satellite dans le domaine de M31 (203–218 kpc)', '8,6e9', 'V 120–130 jusqu’à 23 kpc', 'boule de Jacobi (r_J ≈ 73–126 kpc)',
  (0.023, 0.30), '≥', (0.165, 0.33), 'une seule polarisation par milieu ; halo NFW 4,3e11 (Corbelli+2014) ; 0,10–0,21 pour 2,5e11 ; 0,03–0,10 pour 0,5–1e11',
  'Ca, P (bord)', 'Corbelli+2014 ; vdM+2019 ; Chemin+2009 ; v2_satellites B', 'données + bord posé'),
 ('M33', 'idem, bord à 2 r_J', '8,6e9', 'idem', 'boule de rayon 2 r_J', (0.023, 0.30), '≥', (0.43, 0.98),
  'idem (halo 4,3e11) ; 0,28–0,65 (2,5e11)', 'Ca, P', 'v2_satellites B', 'construction (bord)'),
 ('Sphéroïdes (Draco, Sculptor, Fornax…)', 'satellites dans le domaine de la Voie lactée', '3e5–4e7', 'σ* 9–12', 'boule de Jacobi',
  (0.08, 0.34), '≥', (0.004, 0.007), 'une seule polarisation par milieu ; marges 147–226', 'N', 'V_1106/1240 ; v2_satellites C', 'données'),
 ('Leo I, Leo II', 'satellites lointains (233–258 kpc)', '5,5e6 / 7,4e5', 'σ* 9,3 / 7,5', 'rotors libres de l’hôte (λ_h < 1)', (0.013, 0.024),
  '≥', (0.27, 0.86), 'seulement si l’hôte y laisse des rotors libres ; avec λ_h ≥ 0,95 (R_h ≳ 410–460 kpc) : aucune', 'Ca, I',
  'Bellazzini+2004 ; Piatek+2016 ; V_1237 ; V_1240 ; v2_satellites D', 'conditionnel'),
 ('Voie lactée (paroi, v27)', 'galaxie, domaine', '6e10', 'V_c 181 à 50 kpc', 'paroi vers 180–550 kpc', (0.046, 0.046), 'aucune', ('', ''),
  'aucune sphère stationnaire quel que soit K_u (plancher Π₀/2) : la paroi ne lit pas K_u comme contrainte', 'D',
  'v27 « La paroi des domaines » ; V_1237 Q4', 'construction'),
 ('Voie lactée (voie C)', 'galaxie, domaine', '6e10', '', 'paroi, R_h ≈ 370–460 kpc', (0.046, 0.046), '≤', (0.12, 0.84),
  'voie C posée : existence 𝒬_b ≥ 8,22 ℓ³ → k ≤ 0,84 ; loi intacte + Leo avec la seule activité de naissance → k ≲ 0,12', 'Ca, P',
  'V_1240 Q1–Q3 ; v3_forms C', 'construction (posée)'),
 ('Naines sous M200 ~ 1e11 (voie C)', 'domaines de naines', '1e5–1e9', '', 'paroi', (0.01, 0.05), '≤', (0.005, 0.12),
  'voie C posée : existence k ≤ ((𝒬_b/8,22)^(1/3)/349 kpc)² ; incompatible avec le Grand Nuage (k ≥ 0,07) pour une constante', 'Ca, P',
  'V_1240 Q3 ; v3_forms C', 'construction (posée)'),
 ('M31', 'galaxie hôte', '1,0e11', 'V plat ≈ 230', 'son propre seuil de Hardy', (0.05, 0.05), 'aucune', ('', ''),
  'V ≫ V_∞ : polarisable pour k ≲ 100 ; n’intervient que comme hôte de M33', 'C', 'Chemin+2009', 'données'),
 ('Spirale massive (UGC 2885, super-spirales)', 'galaxie massive', '2,6e11 (UGC 2885)', 'V_f 290 (UGC 2885)', 'seuil de Hardy', (0.05, 0.3), 'aucune', ('', ''),
  'k_crit ≈ 0,6 (V_f/V_∞)² ≈ 190 pour UGC 2885 ; couche d’épaisseur ∝ k^1/2 plus mince : aucune contrainte', 'C', 'v27 ; v1_dwarfs D (échelle)', 'données'),
 ('Lentilles KiDS (galaxies isolées)', 'lentilles faibles', '1e10–1e11', '', 'couche λ < 1, 100–300 kpc', (0.003, 0.05), '≤', (1.0, 1.0),
  'couche ∝ k^1/2 : plus mince est mieux ; ≤ 1 suffit (dernier point SPARC sous la couche pour 169/175 à k = 1) ; borne molle', 'I',
  'v27 « Lentilles faibles » ; Brouwer+2021 (v27)', 'données (molle)'),
 ('Galaxies centrales de groupes et amas', 'bascule galaxies/groupes', '1e11–1e12', 'V_f ≈ 350', 'tout le halo', (0.1, 1.0), 'aucune', ('', ''),
  'bascule fixée par V_f²/σ*² (rapport coût/gain indépendant du rayon) : K_u n’y entre pas', 'D', 'v27 « Groupes et amas »', 'données'),
 ('Galaxies ultra-diffuses de Coma', 'membres d’amas non polarisé', '1e8–1e9', 'σ ≈ 20–50 (DF44 : 33)', 'boule de Jacobi dans l’amas',
  (0.02, 0.1), '≤', (0.5, 1.0), 'seuil des membres V ≈ 30–56 km/s × k^1/2 ; 11/11 polarisables à k = 1 (7/11 en distance projetée) : k ≲ 1, ≈ 0,5 pour les plus lentes',
  'Ca, I', 'Freundlich+2022 ; v27 ; V_1124', 'données (molle)'),
 ('NGC 1052-DF2', 'membre de groupe, sans excès de masse', '1e8', 'σ* 8,4±2,1', 'boule de Jacobi', (0.01, 0.05), '≥', (0.07, 0.23),
  'loi prédit σ ≈ 20 km/s : doit être poussière ; si groupe non polarisé, seuil des membres 30–55 × k^1/2 ; si dans un domaine hôte : aucune', 'I',
  'Danieli+2019 ; v27 (seuil des membres)', 'conditionnel'),
 ('Grand décalage (RC100, z = 0,6–2,5)', 'disques massifs', '1e10–1e11', 'V ≥ 100', 'rayon effectif', (0.1, 0.5), 'aucune', ('', ''),
  'V ≫ V_∞ ; aucune naine de 10–20 km/s mesurée à z > 0 ; seuil prédit indépendant de z', 'D, I', 'v27 « Grand décalage » ; V_1246 Q3', 'données'),
]

hdr = ['objet', 'type', 'M_b [Msun]', 'V [km/s]', 'lieu décisif', 'q/a0', 'contrainte', 'K_u/K_u,v27 min', 'K_u/K_u,v27 max',
       'mécanisme', 'statut', 'référence', 'nature', 'K_eff(q)/K_u,v27 candidat (aux q donnés)']
with open('/home/claude/gkr/dossier_1247/V/table_Ku.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(hdr)
    for (obj, typ, Mb, V, lieu, (q1, q2), c, (k1, k2), mech, st, ref, nat) in R:
        qs = ('%.3g' % q1) if q1 == q2 else ('%.3g–%.3g' % (q1, q2))
        if q2 == 0:
            ke = 'infini (q = 0)'
        else:
            a, b = keff(q2 * A0), keff(q1 * A0)
            ke = ('%.2f' % a) if q1 == q2 else ('%.2f–%.2f' % (a, b))
        fmt = lambda x: '' if x == '' else ('%.3g' % x)
        w.writerow([obj, typ, Mb, V, lieu, qs, c, fmt(k1), fmt(k2), mech, st, ref, nat, ke])
print(open('/home/claude/gkr/dossier_1247/V/table_Ku.csv').read())
open('/home/claude/gkr/dossier_1247/V/v4_table_out.txt', 'w').write('table_Ku.csv written, %d rows\n' % len(R))
