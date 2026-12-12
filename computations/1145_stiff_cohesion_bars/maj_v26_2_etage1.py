#!/usr/bin/env python3
"""Author's request (12 Dec 2026): explain every term of the Stage-I Lagrangian and give its equation
(conventions, Einstein-Hilbert, clock with its geometric objects, condensate and clock coupling,
state field, ordinary matter)."""
import shutil
F = "gkr_v26_2.tex"
shutil.copy(F, "sauvegarde_avant_etage1.tex")
s = open(F, encoding="utf-8").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:90])
    s = s.replace(a, b)

rep(r"""\subsection{Étage~I~: secteur local}

\begin{essentielle}
\mathcal{L}_{\mathrm{I}} = \frac{P}{2}R + \mathcal{L}_{\mathrm{kh}} + \mathcal{L}_{\Psi} + \mathcal{L}_{T\Psi} + \mathcal{L}_u + \mathcal{L}_{\mathrm{mat}}.
\end{essentielle}
""", r"""\subsection{Étage~I~: secteur local}

L'Étage~I rassemble les champs qui ont une dynamique propre, chacun avec sa densité lagrangienne~:
\begin{essentielle}
\mathcal{L}_{\mathrm{I}} = \frac{P}{2}R + \mathcal{L}_{\mathrm{kh}} + \mathcal{L}_{\Psi} + \mathcal{L}_{T\Psi} + \mathcal{L}_u + \mathcal{L}_{\mathrm{mat}}.
\end{essentielle}
\begin{enumerate}
\item $\frac{P}{2}R = \frac{c^4}{16\pi G}R$, avec $R$ la courbure scalaire de la métrique $g_{\mu\nu}$~: le terme d'Einstein--Hilbert de la Relativité Générale. Il donne à l'espace-temps sa dynamique et fixe $G$.
\item $\mathcal L_{\mathrm{kh}}$, le \emph{bloc khronométrique}~: l'énergie d'une horloge cosmique $T(x)$, un champ scalaire dont les surfaces $T = $ const découpent l'espace-temps en tranches. C'est le «~temps qui pèse~»~: un temps qui a une énergie et dont la géométrie des tranches agit sur la matière (équation~\eqref{eq:Lkh}).
\item $\mathcal L_\Psi$, le \emph{condensat}~: un champ de bosons complexe $\Psi$ de masse $m$, libre (équation~\eqref{eq:LPsi}). Sa charge conservée, le nombre de bosons, est la matière sombre de la théorie~; nous l'appelons simplement la charge.
\item $\mathcal L_{T\Psi}$, le \emph{couplage du condensat à l'horloge}~: il verrouille la phase de $\Psi$ sur le rythme de l'horloge (équation~\eqref{eq:LPsi}).
\item $\mathcal L_u$, le \emph{champ d'état}~: un champ scalaire $u$ sans potentiel, qui dit en chaque point quelle fraction $\lambda(u)$ des rotors internes du vide est active, donc dans quelle phase est le milieu (équation~\eqref{eq:Lu}).
\item $\mathcal L_{\mathrm{mat}}$, la \emph{matière ordinaire}~: les champs du Modèle standard, couplés à la seule métrique (équation~\eqref{eq:Lmat}).
\end{enumerate}
Image~: la métrique est la scène, l'horloge le métronome, le condensat le fluide qui remplit la scène, le champ d'état l'interrupteur des rotors, et la matière ordinaire les acteurs, qui ne voient que la scène.
""")

rep(r"""\paragraph{Horloge.}\label{sec:kh} Le champ $T$ définit les tranches $\Sigma_T$, de normale $n_\mu = -\partial_\mu T/Q_T$, d'accélération $a_\mu$ et de courbure extrinsèque $K$~:
\begin{equation}
\mathcal{L}_{\mathrm{kh}} = \frac{P}{2}\big(a_\mu\,\hat\alpha\,a^\mu - \lambda_{\mathrm{kh}}K^2\big), \qquad \beta = 0, \qquad \lambda_{\mathrm{kh}} = \frac{\alpha}{1-2\alpha}.
\end{equation}""", r"""\paragraph{Horloge.}\label{sec:kh} Le champ $T$ définit les tranches $\Sigma_T$. Leur géométrie se lit sur quatre objets~: le rythme de l'horloge $Q_T = \sqrt{-g^{\mu\nu}\partial_\mu T\,\partial_\nu T} > 0$, la normale unitaire $n_\mu = -\partial_\mu T/Q_T$ (la quadrivitesse d'un observateur au repos dans les tranches), son accélération $a_\mu = n^\nu\nabla_\nu n_\mu$ (la force qu'il faut pour rester au repos dans les tranches) et la courbure extrinsèque $K = \nabla_\mu n^\mu$ (le taux d'expansion des tranches, $\bar K \simeq 3H/c$ en cosmologie). Le bloc khronométrique est l'énergie la plus générale, au second ordre en dérivées, qui dépend de ces objets~; avec le coefficient $\beta$ du terme $K_{\mu\nu}K^{\mu\nu}$ pris nul,
\begin{equation}\label{eq:Lkh}
\mathcal{L}_{\mathrm{kh}} = \frac{P}{2}\big(a_\mu\,\hat\alpha\,a^\mu - \lambda_{\mathrm{kh}}K^2\big), \qquad \beta = 0, \qquad \lambda_{\mathrm{kh}} = \frac{\alpha}{1-2\alpha}.
\end{equation}
Le premier terme dépend de l'accélération des tranches, c'est-à-dire du champ de gravitation~; le second, de leur expansion.""")

rep(r"""L'opérateur $\hat\alpha = \hat L_K(I+2\hat L_K)^{-1}$, $\hat L_K = \lambda_{\mathrm{kh}}(I + \mathcal W^\dagger M_\lambda\mathcal W)$, se réduit""",
    r"""L'opérateur $\hat\alpha = \hat L_K(I+2\hat L_K)^{-1}$, $\hat L_K = \lambda_{\mathrm{kh}}(I + \mathcal W^\dagger M_\lambda\mathcal W)$, où $M_\lambda$ est la multiplication par $\lambda(u)$, $\mathcal W$ le lissage d'échelle $\ell_\Psi$ (annexe~\ref{app:horloge}) et l'adjoint est pris pour la mesure de l'action, se réduit""")

rep(r"""\paragraph{Condensat.} Avec $\lambda_C = \hbar/mc$ et $\rho = |\Psi|^2$,
\begin{equation}
\mathcal{L}_{\Psi} =""", r"""\paragraph{Condensat.} Avec $\lambda_C = \hbar/mc$ la longueur d'onde de Compton réduite et $\rho = |\Psi|^2$ une masse volumique,
\begin{equation}\label{eq:LPsi}
\mathcal{L}_{\Psi} =""")

rep(r"""avec $\gamma = 10^{-7}$ et $m$ non fixée,""",
    r"""où $\partial^\mu = g^{\mu\nu}\partial_\nu$. $\mathcal L_\Psi$ est le lagrangien de Klein--Gordon d'un boson complexe libre~: l'invariance sous $\Psi \to e^{\mathrm i\theta}\Psi$ conserve le courant $j^\mu \propto \mathrm i(\Psi^*\partial^\mu\Psi - \Psi\partial^\mu\Psi^*)$, dont la charge est le nombre de bosons, et dans la limite non relativiste, en posant $\Psi = e^{-\mathrm imc^2t/\hbar}\,\phi$ avec $\phi$ lentement variable, il redonne l'équation~\eqref{eq:gp} pour $\psi \propto \phi$. $\mathcal L_{T\Psi}$ mesure l'écart entre la dérivée de $\Psi$ le long de la normale aux tranches et une rotation de phase au rythme de l'horloge, $Q_T/\lambda_C$~: il est nul quand la phase du condensat tourne exactement à ce rythme, et coûte sinon, avec un poids $\gamma$. Nous prenons $\gamma = 10^{-7}$ et $m$ non fixée,""")

rep(r"""\paragraph{Champ d'état.} Chaque domaine $k$ porte son propre champ d'état, $\mathcal{L}_u = -\frac{K_u}{2}\sum_k(\partial u_k)^2$, sans potentiel propre,""",
    r"""\paragraph{Champ d'état.} Chaque domaine $k$ porte son propre champ d'état, de lagrangien
\begin{equation}\label{eq:Lu}
\mathcal{L}_u = -\frac{K_u}{2}\sum_k g^{\mu\nu}\partial_\mu u_k\,\partial_\nu u_k, \qquad \lambda_k = \sin^2\!\Big(\frac{\pi u_k}{2}\Big),
\end{equation}
sans potentiel propre~: seul le coût de ses variations, de raideur $K_u$, lui est attribué,""")

rep(r"""la fraction de rotors actifs du domaine est $\lambda_k = \sin^2(\pi u_k/2) \in [0,1]$~:""",
    r"""la fraction de rotors actifs du domaine est $\lambda_k \in [0,1]$~:""")

# ordinary matter paragraph, inserted before Stage II
rep(r"""\subsection{Étage~II~: contraintes sur les tranches}""",
    r"""\paragraph{Matière ordinaire.} Les champs du Modèle standard, notés collectivement $\psi_m$, n'entrent que par
\begin{equation}\label{eq:Lmat}
\mathcal L_{\mathrm{mat}} = \mathcal L_{\mathrm{MS}}(g_{\mu\nu}, \psi_m), \qquad T^{(\mathrm{mat})}_{\mu\nu} = -\frac{2}{\sqrt{-g}}\,\frac{\delta(\sqrt{-g}\,\mathcal L_{\mathrm{mat}})}{\delta g^{\mu\nu}},
\end{equation}
sans couplage à $T$, à $\Psi$ ni à $u$~: c'est le couplage minimal, qui garantit le principe d'équivalence faible pour la matière ordinaire et son mouvement géodésique \st{P, D}. Pour les applications astrophysiques, les baryons sont un fluide parfait de masse volumique $\rho_b$, d'énergie interne spécifique $e$ et de pression $p$, de lagrangien sur couche $\mathcal L_{\mathrm{mat}} = -\rho_b(c^2 + e)$ et de tenseur $T^{(\mathrm{mat})}_{\mu\nu} = (\rho_bc^2 + \rho_be + p)\,u_\mu u_\nu/c^2 + p\,g_{\mu\nu}$.

\subsection{Étage~II~: contraintes sur les tranches}""")

open(F, "w", encoding="utf-8").write(s)
print("ok")
