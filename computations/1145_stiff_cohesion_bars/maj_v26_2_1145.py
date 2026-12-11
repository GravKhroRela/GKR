#!/usr/bin/env python3
"""Dossier 1145: stiff cohesion ('springs between rotors') does not save the bars."""
import shutil
F = "gkr_v26_2.tex"
shutil.copy(F, "sauvegarde_avant_1145.tex")
s = open(F, encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:80])
    s = s.replace(a, b)
rep("freine environ quatre fois plus que ce qui est mesuré ($\\dot\\Omega_p \\simeq -19$ contre $-4{,}5 \\pm 1{,}4$).",
    r"""freine environ quatre fois plus que ce qui est mesuré ($\dot\Omega_p \simeq -19$ contre $-4{,}5 \pm 1{,}4$).

\paragraph{Une cohésion plus raide \st{D, C}.} Lier plus fortement les rotors voisins ne chauffe pas la charge~: cela la raidit, avec une vitesse du son $c_s^2 = 4\pi G\rho\,\kappa$. La résonance avec la barre devient $\omega_0^2 + c_s^2k^2 = 4\Omega_p^2$, avec $k^2 \ge 6/r^2$~: elle recule vers l'extérieur, où la barre force moins, et le couple absorbé y est celui du milieu froid évalué à la résonance déplacée (à $20\,\%$ près, problème forcé) \st{D, C}. Mais un milieu raide emporte l'énergie reçue en ondes et ne sature plus, alors que dans la charge froide les résonances internes saturent en amplitude (le déplacement de la charge les désaccorde) et ne transmettent que $4$ à $5\,\%$ du couple linéaire. Le gain est donc annulé tant que la cohésion reste modérée~: avec $\kappa = 1$ à $3\,\mathrm{kpc^2}$, le freinage de la barre de la Voie lactée augmente ($\dot\Omega_p \simeq -24$ à $-27$). Il faut $\kappa \simeq 30$--$100\,\mathrm{kpc^2}$, ou $\kappa = \kappa_0\,\mathcal U_1''^2$ avec $\kappa_0 \simeq 3$--$10$, pour atteindre la mesure~; la charge serait alors lissée sur plusieurs kpc dans toutes les galaxies, et SPARC rejette ces raideurs ($\Delta\chi^2 \ge +550$ et $\ge +1\,800$ face à la loi seule, contre $-500$ et $-770$ aux meilleures valeurs) \st{C}.""")
rep("ni un couplage partiel réciproque ni un relâchement de la contrainte du vide ne l'évitent sans ramener l'effet du champ extérieur",
    "ni un couplage partiel réciproque ni un relâchement de la contrainte du vide ne l'évitent sans ramener l'effet du champ extérieur, et une cohésion assez raide pour l'éviter est exclue par les courbes de rotation")
open(F, "w", encoding="utf-8").write(s)
print("ok")
