#!/usr/bin/env python3
"""v26.2.4 (author's plan, 12 Dec 2026): bulk longitudinal cohesion written as an explicit contact
term of the condensate (reduced Stage-I action), longitudinal part removed from Stage II (no double
counting), two equivalent forms of the condensate equation, table of what belongs to each stage,
open question on dynamic rotors and wall inertia."""
import shutil
F = "gkr_v26_2.tex"
shutil.copy(F, "sauvegarde_avant_v26_2_4.tex")
s = open(F, encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:90])
    s = s.replace(a, b)

rep("\\date{Version 26.2, révision du 12 décembre 2026}", "\\date{Version 26.2.4, révision du 12 décembre 2026}")

rep(r"""\paragraph{Matière ordinaire.} Les champs du Modèle standard""",
    r"""\paragraph{Interaction effective du condensat induite par la cohésion des rotors \st{D}.}\label{sec:contact} Dans les conditions de l'annexe~\ref{app:contact} --- phase uniforme ($\lambda$ et $\kappa$ constants), tranche plate, branche longitudinale ($\nabla\times\mathbf X = 0$, par exemple $\Pv = 0$), termes de bord nuls ou fixés ---, la partie longitudinale de la cohésion de l'Étage~II est exactement une interaction de contact entre les quanta du condensat. Avec $n = |\Psi|^2/m$ et $\bar n = \bar\rho/m$, on l'écrit dans le secteur du condensat~:
\begin{essentielle}\label{eq:Lcontact}
\mathcal L_{\mathrm{contact}} = -\frac{g}{2}\,(n - \bar n)^2, \qquad g = 4\pi G\,\kappa\,\lambda^3 m^2,
\end{essentielle}
et l'on retire simultanément la même contribution de l'Étage~II, pour ne pas la compter deux fois~:
\begin{equation}\label{eq:reduite}
\mathcal L_{\mathrm I}^{\mathrm{réd}} = \mathcal L_{\mathrm I} + \mathcal L_{\mathrm{contact}}, \qquad
\mathcal L_{\mathrm{II}}^{\mathrm{réd}} = \mathcal L_{\mathrm{II}} + \frac{g}{2}\,(n - \bar n)^2,
\end{equation}
si bien que $\mathcal L_{\mathrm I}^{\mathrm{réd}} + \mathcal L_{\mathrm{II}}^{\mathrm{réd}} = \mathcal L_{\mathrm I} + \mathcal L_{\mathrm{II}}$ à des termes de bord près~: c'est une réécriture exacte, qui ne change aucune prédiction. Ce terme n'ajoute aucun paramètre libre ($g$ est fixé par $\kappa$ et $m$)~; c'est une interaction locale entre densités de charge~; il disparaît de lui-même en phase non polarisable ($\lambda = 0$)~; il donne directement la pression de contact $2\pi G\kappa\lambda^3\rho^2$ issue de la cohésion des rotors~; et il fournit une origine microscopique possible des collisions de la charge, qui reste à confirmer (annexe~\ref{app:contact}). L'expression générale~\eqref{eq:L2} reste indispensable en géométrie quelconque et à la paroi, où la variation de $\lambda$ ajoute un terme de surface réparti dans la transition, et pour la polarisation transverse, dont le coût en rotationnel reste à l'Étage~II.

Le tableau~\ref{tab:etages} résume la répartition.
\begin{table}[h]
\centering\small
\caption{Répartition des ingrédients entre les deux étages.}\label{tab:etages}
\begin{tabular}{ll}
\toprule
Élément & Étage \\
\midrule
Métrique, horloge, condensat, champ d'état & I \\
Contact longitudinal de volume, équation~\eqref{eq:Lcontact} & I (action réduite) \\
Potentiel constitutif $\mathcal U_1$ (rotors à l'équilibre) & II \\
Polarisation transverse & II \\
Contraintes de Gauss et de neutralité du vide & II \\
Cohésion complète à la paroi & II \\
Dynamique quantique des rotors, inertie et mémoire des liens & extension future de I \\
\bottomrule
\end{tabular}
\end{table}

\paragraph{Matière ordinaire.} Les champs du Modèle standard""")

rep(r"""où $\mathbf S = \lambda[\mathcal U_u'(|\mathbf X|)\hat{\mathbf X} - 4\pi G\kappa D_i(\lambda D_i\mathbf X)]$ porte le soutien des rotors et la cohésion \st{D}.""",
    r"""où $\mathbf S = \lambda[\mathcal U_u'(|\mathbf X|)\hat{\mathbf X} - 4\pi G\kappa D_i(\lambda D_i\mathbf X)]$ porte le soutien des rotors et la cohésion \st{D}. Dans les conditions de l'équation~\eqref{eq:Lcontact}, la même équation s'écrit de façon équivalente avec le contact explicite~:
\begin{equation}\label{eq:gpcontact}
\mathrm{i}\hbar\,\partial_t\psi = -\frac{\hbar^2}{2m}\nabla^2\psi + m\big[c^2\Phi_T - \tilde\Lambda_{\bar\rho} - \sigma_*^2\,\mathcal W^\dagger[\lambda]\big]\psi + g\,(n - \bar n)\,\psi, \qquad \Delta_h\tilde\Lambda_{\bar\rho} = -D\cdot\big(\lambda\,\mathcal U_u'(|\mathbf X|)\hat{\mathbf X}\big),
\end{equation}
où $\mathbf X$ est déterminé avec la seule cohésion transverse. En effet, à $\lambda$ constant et sur la branche $n_{\mathrm{vac}} = 0$, $D\cdot\mathbf X = -\lambda(\rho - \bar\rho)$~; la partie longitudinale de la cohésion contribue à $\Lambda_{\bar\rho}$ pour $-4\pi G\kappa\lambda^3(\rho - \bar\rho)$, soit exactement le potentiel par quantum $g(n - \bar n)$, tandis que la partie transverse, de divergence nulle, n'y contribue pas \st{D}. La force par unité de masse du contact est $-4\pi G\kappa\lambda^3\nabla\rho$.""")

rep(r"""\item \textbf{Mathématiques}""",
    r"""\item \textbf{Rotors dynamiques.} La réalisation à quatre états est exacte à l'équilibre (annexe~\ref{app:rotors}), mais faire passer la dynamique des rotors à l'Étage~I demande encore trois choses~: une action d'énergie positive qui garde la bonne densité gravitationnelle (une médiation qui reproduit exactement la source a une énergie cinétique indéfinie)~; une inertie des liens portée par la même déformation que la cohésion, sans quoi le front dépasse $c$ à la paroi dès que le champ normal et $\partial_u\lambda$ sont non nuls ($v/c \ge 1{,}0006$ avec les constantes de la v26.2 pour un exemple de paroi), une inertie de vitesse propre $v_* \le c$ rétablissant la borne~; et le couplage au courant du condensat, à la métrique et à l'horloge, avec la stabilité du système couplé \st{O}. Le transfert du contact de volume (équation~\eqref{eq:Lcontact}) est la première étape, exacte~; celui de la dynamique des rotors est la suivante.
\item \textbf{Mathématiques}""")
open(F, "w", encoding="utf-8").write(s)
print("ok")
