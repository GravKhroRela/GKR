# 1204 — BILAN : le soutien comme mode de la métrique (voie A) — NON

18 décembre 2026. E : E/ANALYTIQUE.md, e1204.py (sympy). V : V/V_1204.md et six scripts (numpy, scipy ; sympy absent de son python, dérivations à la main) ; V n'a pas lu E. E et V s'accordent sur toutes les formules ; V corrige la lecture de Q1.

## Résultats

| Question | Retenu | Contenu |
|---|---|---|
| Cadre | **[C] (E = V)** | E_grav = (1/8πG)∫[2∇φ·∇ψ − (∇ψ)²] + ∫(ρφ + 3pψ). ∇²ψ = 4πGρ ; ∇²(φ − ψ) = 12πGp ; ∇²φ = 4πG(ρ + 3p). Terme khronométrique (β = λ = 0) : −(α/16πG)∫(∇φ)², G_N = G/(1 − α/2) (normalisation Blas–Pujolàs–Sibiryakov ; chez Blanchet–Skordis, α_BS = α/2 et G_N = G/(1 − α_BS)). |
| Q1 | **[D, N] ; V corrige la lecture de E** | Sur la solution : E = −(1/8πG)∫(∇φ)² + (1/8πG)∫(∇σ)², σ = φ − ψ (E : sympy ; V : 2e-9 radial, 1e-15 FFT 3D non sphérique). **Mais** ce signe + est le retournement générique de toute énergie quadratique à source linéaire. Hors de la solution, E_grav = (1/8πG)∫[(∇φ)² − (∇σ)²] : **le glissement a une raideur −1/8πG, de mauvais signe**, et il est contraint par les sources, sans dynamique propre. La RG ne fournit pas un « soutien » au sens d'une raideur positive. |
| Q2 | **[C] (E = V)** | Charge couplée par ρ_c(aφ + bψ) : interaction a + b ; énergie propre δ = (a + b)² − (1 − α/2)b². « Interaction unité, δ = 0 » ⇔ a + b = 1 et b² = G_N/G. En RG : (a, b) = (0, 1) ou (2, −1). Une charge sans pression (b = 0) a δ = 1 pour tout α. La branche (0, 1) exige une pression p = ρ_c c²/3 tenue par une force non gravitationnelle, et viole la condition d'énergie dominante (V). |
| Q3 | **[C] (E = V)** | Inertie/masse active = 1 − 2b/3 (1/3 ou 5/3 en RG ; négative pour la branche b > 0 à α = 1,9). Lentilles/dynamique = 1 ∓ ½√(1 − α/2) : 0,50/1,50 (α = 0), 0,646/1,354 (α = 1), 0,888/1,112 (α = 1,9). |
| Q4 | **[D, N] (V, plus complet que E)** | Tolman–Laue annule le monopôle du couplage à ψ loin d'un système isolé (b effectif nul, δ = 1). Une pression isotrope non uniforme ne tient pas au premier ordre : la charge devrait être uniforme dans son domaine, alors que la v26 veut q(x) qui suit les baryons. Boule à paroi (numérique) : force intérieure normale, mais charge invisible du dehors (masse, inertie et lentille extérieures nulles). Une contrainte anisotrope en 1/r³ échappe à Laue, mais le glissement devient de longue portée et les lentilles ne voient que la moitié de la masse. |
| Q5 | **[Ca] (littérature, V)** | δ = 0 ⇔ b² = G_N/G : un nombre pur, mais c'est l'équation d'état de la charge, pas α. Pour β = λ = 0 : α₁ = −4α ⇒ |α| ≲ 1e-5 (LLR, PSR J1738+0333) ; α₂ singulier (khronon non propagatif) ; BBN α ≲ 0,2. α = 1 et 1,9 exclus si α est constant ; on retombe sur b ≈ ±1. |
| Q6 | **[I] (V)** | Lentilles : Brouwer et al. 2021 (accord avec la gravité modifiée ; écart précoces/tardives ≥ 6σ) ; Mistele et al. 2024 (la RAR des lentilles prolonge la RAR cinématique ; systématiques ~0,05–0,1 dex). Une charge qui ne lentille que la fraction f de sa masse décale la RAR des lentilles de −0,30 dex (f = ½) ou +0,18 dex (f = 3/2) en faible accélération : exclu. |

## Critères
- **C1** : OUI au sens littéral (énergie sur la solution de coefficient 1/8πG), **NON au sens d'une raideur positive** (V).
- **C2** : OUI formellement (b² = G_N/G), au prix d'une pression relativiste tenue par autre chose que la gravité.
- **C3** : **NON** (inertie, lentilles, Tolman–Laue, uniformité).
- **C4** : PARTIEL au sens formel, NON sur le fond.
- **Verdict : la voie A ne dérive pas δ = 0 pour une charge séparée.** Elle transforme δ = 0 en une exigence sur l'équation d'état de la charge, qui échoue sur l'inertie, les lentilles et Tolman–Laue.

## Ce qui en sort pour la suite
La structure qui marche est celle de Blanchet–Skordis reprise par la note de l'auteur sur l'hybride (revue : claude/revue_note_hybride_khronon.md). À α = 2 (normalisation BPS, α_BS = 1), le bloc gravitationnel statique devient −(φ − ψ)² : la tangence est portée par la gravité totale, sans charge séparée, avec φ = ψ. Les bornes de Q5 (α₁ = −4α, BBN) s'appliquent partout où cette phase est active : elles imposent la bascule λ → 0 dans le Système solaire, chez les pulsars binaires et dans l'Univers primordial.

## Rétractations (E, message à l'auteur)
- « La relativité générale contient bien un soutien de raideur exactement G » : à nuancer. Le coefficient 1/8πG est celui de l'énergie sur la solution ; hors de la solution, la raideur du glissement est négative, et le glissement n'a pas de dynamique propre.

## Hypothèses cachées du protocole (V)
Confusion entre valeur sur la solution et raideur hors de la solution ; ψ se couple à toute la trace T^kk ; équation sans trace perdue par restriction de l'ansatz avant variation ; b ~ 1 suppose une pression relativiste ; (i) et (ii) doivent tenir localement ; normalisation de α ambiguë (BPS / BS) ; β = λ = 0 avec α ≠ 0 n'est pas un point régulier du formalisme post-newtonien.

## Ce que le dossier ne doit pas affirmer
1. Que la RG fournit une raideur positive 1/8πG qu'une charge pourrait occuper.
2. Que la voie A dérive δ = 0.
3. Que le khronon (α) corrige les lentilles et l'inertie d'une charge séparée.
4. Qu'une charge à pression isotrope peut suivre le profil q(x) de la v26.
5. Que α = 2 (BPS) est compatible avec les bornes PPN et BBN là où la phase est active.

## Références (V)
Blas, Pujolàs & Sibiryakov, JHEP 04 (2011) 018, doi 10.1007/JHEP04(2011)018 ; Blanchet & Skordis, JCAP 11 (2024) 040, arXiv:2404.06584 ; Will, Living Rev. Relativ. 17 (2014) 4, doi 10.12942/lrr-2014-4 ; Brouwer et al., A&A 650 (2021) A113, doi 10.1051/0004-6361/202040108 ; Mistele et al., JCAP 04 (2024) 020, doi 10.1088/1475-7516/2024/04/020.
