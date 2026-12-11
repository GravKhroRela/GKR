#!/usr/bin/env python3
"""Author's form requests (11 Dec 2026): title, subtitle, date, short abstract (black holes to
cosmology), larger essential equations, Einstein-form field equations, table 1 layout,
rigorous remainders instead of '+ ...', thermodynamic convergence theorem, wave/fluid duality."""
import shutil
F = "gkr_v26_2.tex"
shutil.copy(F, "sauvegarde_avant_forme.tex")
s = open(F, encoding="utf-8").read()

def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:90])
    s = s.replace(a, b)

def essential(anchor):
    """Turn the equation environment that contains `anchor` into an `essentielle` environment."""
    global s
    assert s.count(anchor) == 1, anchor[:80]
    i = s.index(anchor)
    b = s.rindex("\\begin{equation}", 0, i)
    e = s.index("\\end{equation}", i)
    assert "\\end{equation}" not in s[b:i]
    s = s[:b] + "\\begin{essentielle}" + s[b + len("\\begin{equation}"):e] + "\\end{essentielle}" + s[e + len("\\end{equation}"):]

# --- preamble: environment for essential equations (font one step larger, baseline unchanged)
rep("\\setlength{\\emergencystretch}{3em}",
    "\\setlength{\\emergencystretch}{3em}\n\\newenvironment{essentielle}{\\begingroup\\fontsize{12.6}{13.6}\\selectfont\\equation}{\\endequation\\endgroup}")

# --- title, subtitle, date
rep("\\title{\\textbf{Gravitation khronodynamique relativiste}}",
    "\\title{\\textbf{Gravitation Khronodynamique Relativiste}\\\\[0.5em]\\large\\textit{Le temps qui pèse}}")
rep("\\date{Manuscrit de travail, version 26.2, révision du 10 décembre 2026}",
    "\\date{Version 26.2, révision du 11 décembre 2026}")

# --- short abstract
i0 = s.index("\\begin{abstract}"); i1 = s.index("\\end{abstract}")
s = s[:i0] + r"""\begin{abstract}
\noindent Nous proposons une théorie relativiste de la gravitation qui couvre, dans un seul cadre, les trous noirs, le Système solaire, les galaxies, les amas et la cosmologie. Une horloge cosmique feuillette l'espace-temps~; sur chacune de ses tranches, le vide gravitationnel peut se polariser, comme un diélectrique fait de rotors internes. Non polarisable, il redonne la Relativité Générale avec une matière sombre froide~: même cosmologie linéaire que le modèle standard, ondes gravitationnelles à la vitesse $c$, trous noirs statiques à horizon universel. Polarisable, il donne dans les galaxies une loi de type MOND, dont l'échelle $a_0$ est fixée par l'énergie du vide. La matière sombre de la théorie est la charge d'un condensat de bosons~; elle partage le potentiel des rotors et, au repos, porte exactement le supplément de champ qu'exige la loi. La loi n'est donc pas posée~: c'est l'état d'équilibre unique vers lequel la charge converge thermodynamiquement. La théorie a six degrés de liberté, aucune vitesse supérieure à $c$, et respecte le principe d'équivalence. Nous la confrontons aux observations, des courbes de rotation aux lentilles et aux amas, et nous indiquons les points où elle échoue.
""" + s[i1:]

# --- table 1: wrap long cells
rep("\\begin{tabularx}{\\linewidth}{llXl}",
    "\\begin{tabularx}{\\linewidth}{>{\\raggedright\\arraybackslash}p{1.6cm}>{\\raggedright\\arraybackslash}p{4.6cm}>{\\raggedright\\arraybackslash}X>{\\raggedright\\arraybackslash}p{1.0cm}}")
rep("$c/H_\\Lambda$ & $5\\,252\\,\\mathrm{Mpc}$ ($H_\\Lambda = 57{,}1\\,\\mathrm{km\\,s^{-1}\\,Mpc^{-1}}$~; avec Planck 2018, $5\\,379\\,\\mathrm{Mpc}$ et $a_0 = 1{,}105\\times10^{-10}\\,\\mathrm{m\\,s^{-2}}$) & fixe $a_0 = cH_\\Lambda/\\sqrt{24}$ & P \\\\",
    "$c/H_\\Lambda$ & $5\\,252\\,\\mathrm{Mpc}$ ($H_\\Lambda = 57{,}1\\,\\mathrm{km\\,s^{-1}\\,Mpc^{-1}}$)$^{a}$ & fixe $a_0 = cH_\\Lambda/\\sqrt{24}$ & P \\\\")
rep("$\\alpha$ & $3\\times10^{-6}$ (fenêtre $[3,5]\\times10^{-6}$, bornée en haut par les pulsars binaires) & bloc khronométrique et pénalité d'expansion & P, C \\\\",
    "$\\alpha$ & $3\\times10^{-6}$, fenêtre $[3,5]\\times10^{-6}$$^{b}$ & bloc khronométrique et pénalité d'expansion & P, C \\\\")
rep("$\\ell_\\Psi$, $p$ & $0{,}5\\,\\mathrm{pc}$, $4$ & lissage, source du lissage & P \\\\\n\\bottomrule\n\\end{tabularx}",
    "$\\ell_\\Psi$, $p$ & $0{,}5\\,\\mathrm{pc}$, $4$ & lissage, source du lissage & P \\\\\n\\bottomrule\n\\end{tabularx}\n\n\\smallskip\\raggedright\\footnotesize $^{a}$~Avec la constante de Hubble de Planck 2018~: $5\\,379\\,\\mathrm{Mpc}$ et $a_0 = 1{,}105\\times10^{-10}\\,\\mathrm{m\\,s^{-2}}$. $^{b}$~Bornée en haut par les pulsars binaires, en bas par la non-percolation des domaines polarisables.")

# --- rigorous remainders
rep("= \\frac{p^2}{2} + \\frac{p^3}{3a_0} + \\dots, \\qquad p \\le a_0,",
    "= \\frac{p^2}{2} + \\frac{p^3}{3a_0} + \\frac{3p^4}{16a_0^2} + O\\Big(\\frac{p^5}{a_0^3}\\Big), \\qquad p \\le a_0,")
rep("$V_c^2 = V_f^2 + \\frac58\\,GM_b/r + \\dots$~: c'est une prédiction sans paramètre",
    "$V_c^2 = V_f^2 + \\frac58\\,GM_b/r + O(GM_br_M/r^2)$, avec $r_M = \\sqrt{GM_b/a_0}$ (annexe~\\ref{app:charge})~: c'est une prédiction sans paramètre")
rep("V_c^2 = V_f^2 + \\frac{5GM_b}{8r} + \\frac{5GM_br_M}{128\\,r^2} + \\dots",
    "V_c^2 = V_f^2 + \\frac{5GM_b}{8r} + \\frac{5GM_br_M}{128\\,r^2} + \\frac{GM_br_M^2}{128\\,r^3} + O\\Big(\\frac{GM_br_M^3}{r^4}\\Big), \\qquad r_M = \\sqrt{GM_b/a_0}")
rep("$\\Delta\\Sigma = V_f^2/4GR + 5M_b/8\\pi R^2 + \\dots$ Le coefficient",
    "$\\Delta\\Sigma = V_f^2/4GR + 5M_b/8\\pi R^2 + O(M_br_M/R^3)$. Le coefficient")
rep("$g_b = (\\eta^2-1)p + \\eta^3p^2/a_0 + \\dots$",
    "$g_b = (\\eta^2-1)p + \\eta^3p^2/a_0 + O(p^3/a_0^2)$")

# --- Einstein form of the field equations
rep("La variation par rapport à la métrique donne $G_{\\mu\\nu} + \\Lambda_{\\mathrm{eff}}g_{\\mu\\nu} = 8\\pi G\\,T^{\\mathrm{tot}}_{\\mu\\nu}/c^4$, avec $\\Lambda_{\\mathrm{eff}} = 8\\pi G\\varepsilon_\\Lambda/c^4$ (annexe~\\ref{app:hamilton}).",
    r"""La variation par rapport à la métrique donne les équations d'Einstein, dont le second membre rassemble tous les secteurs de l'action~:
\begin{essentielle}\label{eq:einstein}
G_{\mu\nu} + \Lambda_{\mathrm{eff}}\,g_{\mu\nu} = \frac{8\pi G}{c^4}\Big(T^{(\mathrm{mat})}_{\mu\nu} + T^{(\Psi)}_{\mu\nu} + T^{(\mathrm{kh})}_{\mu\nu} + T^{(u)}_{\mu\nu} + T^{(\mathrm{II})}_{\mu\nu}\Big), \qquad \Lambda_{\mathrm{eff}} = \frac{8\pi G\,\varepsilon_\Lambda}{c^4},
\end{essentielle}
où $T^{(\Psi)}$ inclut le couplage $\mathcal L_{T\Psi}$, $T^{(\mathrm{kh})}$ est le tenseur de l'horloge et $T^{(\mathrm{II})}$ celui de l'Étage~II (annexe~\ref{app:hamilton}). L'identité de Bianchi impose $\nabla^\mu$ de la somme nul~: énergie et impulsion sont conservées globalement, et la matière ordinaire, couplée à la seule métrique, suit les géodésiques \st{D}. L'équation de l'horloge et celle du champ d'état sont données en annexe~\ref{app:hamilton}.""")

# --- wave / fluid duality, after the GP paragraph
rep("en phase polarisable, la charge garde son inertie et reçoit en symétrie sphérique la force de soutien $\\mathcal U_1'(4\\pi G|\\mathbf P_c|)$, opposée au champ.",
    r"""en phase polarisable, la charge garde son inertie et reçoit en symétrie sphérique la force de soutien $\mathcal U_1'(4\pi G|\mathbf P_c|)$, opposée au champ.

\paragraph{La charge, onde et fluide \st{D, Ca}.} La charge est un champ, donc une onde~; aux échelles des galaxies, elle se comporte pourtant comme un fluide. Comme la lumière, qui suit des rayons à grande échelle et ne montre ses franges que dans le détail, elle a deux visages, et la théorie a besoin des deux. Avec $\psi = \sqrt{\rho/m}\,e^{\mathrm iS/\hbar}$ et $\mathbf v = \nabla S/m$ (transformation de Madelung), l'équation~\eqref{eq:gp} équivaut exactement à
\begin{essentielle}\label{eq:madelung}
\partial_t\rho + \nabla\cdot(\rho\mathbf v) = 0, \qquad \partial_t\mathbf v + (\mathbf v\cdot\nabla)\mathbf v = -\nabla\Phi_{\mathrm{eff}} + \frac{\hbar^2}{2m^2}\,\nabla\Big(\frac{\nabla^2\sqrt\rho}{\sqrt\rho}\Big),
\end{essentielle}
avec $\Phi_{\mathrm{eff}} = c^2\Phi_T - \Lambda_{\bar\rho} - \sigma_*^2\mathcal W^\dagger[\lambda]$, qui contient la gravité, le soutien des rotors et la cohésion. Cinq conséquences en découlent.
\begin{enumerate}
\item \emph{Un fluide parfait aux grandes échelles.} Le dernier terme, la pression quantique, est d'ordre $(\lambda_{\mathrm{dB}}/L)^2$ par rapport aux autres, avec $\lambda_{\mathrm{dB}} = h/mv \simeq 0{,}2\,\mathrm m\,(10^{-2}\,\mathrm{eV}/mc^2)(200\,\mathrm{km\,s^{-1}}/v)$ dans la fenêtre de masse retenue~: à l'échelle d'une galaxie, la charge est un fluide sans viscosité, et la loi, la loi d'aire et la pression de cohésion sont des propriétés de ce fluide \st{D}. La longueur de Jeans quantique, $(\hbar^2/Gm^2\rho)^{1/4}$, est de l'ordre de $10^{-2}$~unité astronomique~: elle ne lisse aucune structure \st{Ca}.
\item \emph{Un écoulement sans tourbillon.} Comme $\mathbf v$ est un gradient, $\nabla\times\mathbf v = 0$ partout sauf sur des lignes de tourbillon dont la circulation est quantifiée ($h/m$). La charge ne peut tourner qu'en formant un réseau de tourbillons~: c'est pourquoi elle reste au repos à grande échelle, son moment angulaire n'entrant dans le champ que par $(v_{\mathrm{rot}}/V)^2 \le 0{,}02$ (annexe~\ref{app:charge}) \st{D, C}.
\item \emph{Des ondes dans un milieu au repos.} Linéarisée autour de l'équilibre, la charge polarisée propage des ondes de relation de dispersion $\omega^2 = \omega_0^2 + c_s^2k^2 + (\hbar k^2/2m)^2$~: oscillation propre due aux rotors ($\omega_0^2 = 4\pi G\rho\,\mathcal V''$ le long du champ, $4\pi G\rho\,\mathcal V'/q$ en travers), son dû à la cohésion ($c_s^2 = 4\pi G\kappa\rho$), dispersion quantique négligeable. C'est ce milieu qui répond aux barres et aux satellites (section~\ref{sec:obs}) \st{D}.
\item \emph{Deux fluides.} Le nombre d'occupation, $n\lambda_{\mathrm{dB}}^3 \sim 10^{14}$ au voisinage du Soleil pour $mc^2 = 10^{-2}\,\mathrm{eV}$, rend la charge très dégénérée~: comme l'hélium superfluide, elle se sépare en un condensat au repos, qui porte la loi, et une fraction normale chaude, qui porte la chaleur et s'évade \st{Ca}.
\item \emph{L'onde fait la convergence.} Les collisions et l'amplification de Bose, qui thermalisent la charge et la font converger vers la loi (section~\ref{sec:convergence}), sont des effets d'onde à l'échelle de $\lambda_{\mathrm{dB}}$~; les franges d'interférence de même taille sont lissées par $\ell_\Psi$ (annexe~\ref{app:horloge}). Le fluide décrit l'état~; l'onde décrit le chemin pour y arriver \st{D}.
\end{enumerate}
En phase non polarisable, $\Phi_{\mathrm{eff}}$ se réduit au potentiel gravitationnel et~\eqref{eq:madelung} décrit une poussière froide~: le visage fluide redonne la matière sombre froide de la cosmologie.""")

# --- thermodynamic convergence theorem, before 'Domaine polarisable borné'
rep("\\subsection{Domaine polarisable borné}\\label{sec:conservation}",
    r"""\subsection{Convergence thermodynamique vers la loi}\label{sec:convergence}

Une loi d'équilibre n'a de sens que si la charge y arrive d'elle-même, quel que soit son état de départ. Image~: dans un bol lisse et sans bosse, une bille finit toujours au même fond, pourvu qu'un frottement lui retire son énergie~; ici, le bol est l'énergie de la charge, le frottement ce sont les collisions et l'évaporation, et le fond est la loi.

\paragraph{Énergie de la charge \st{D}.} Dans un domaine polarisable ($\lambda = 1$, $n_{\mathrm{vac}} \equiv 0$) et à baryons donnés, l'énergie de la charge au repos ne dépend que de son champ propre $\mathbf q = 4\pi G\,\mathbf P_c$~:
\begin{essentielle}\label{eq:E0}
E_0[\mathbf q] = \frac{1}{4\pi G}\int_{\mathcal D}\Big[\mathcal V(|\mathbf q|) - \mathbf g_b\cdot\mathbf q + \frac{\kappa}{2}\,|D\mathbf q|^2\Big]\,dV, \qquad \mathcal V(p) = \mathcal U_1(p) - \frac{p^2}{2},
\end{essentielle}
définie sur l'ensemble $\mathcal A$ des champs irrotationnels ($\mathbf q = -D\phi$), bornés par $|\mathbf q| \le a_0$, de charge totale $N$ fixée. Le terme $-p^2/2$ retiré de $\mathcal U_1$ est l'autogravité de la charge, exactement compensée par la partie $p$ du soutien ($\mathcal U_1' = p + \mathcal V'$).

\paragraph{Théorème (convergence) \st{D}.} \emph{(i) $E_0$ admet sur $\mathcal A$ un minimum unique $\mathbf q_*$. (ii) Sans cohésion, $\mathbf q_*$ est la loi~\eqref{eq:loi} partout où la charge disponible suffit~; avec la cohésion, c'est la solution de~\eqref{eq:coh}. (iii) Une charge collisionnelle dont les quanta qui franchissent la marche s'évadent a une énergie liée qui décroît jusqu'à $E_0[\mathbf q_*]$, et son état converge vers $\mathbf q_*$.}

\emph{Démonstration.}
\begin{enumerate}
\item \emph{Convexité stricte.} $\mathcal V(p) = a_0^2(1-s)^3(\frac53 + s)$, avec $s = \sqrt{1-p/a_0}$, est strictement croissante et strictement convexe sur $[0, a_0]$~: $\mathcal V'(p) = 2p(1/s - 1) > 0$ et $\mathcal V''(p) = 1/s + 1/s^3 - 2 > 0$ pour $p > 0$. Composée avec la norme euclidienne, strictement convexe hors des directions parallèles, $\mathcal V(|\mathbf q|)$ est strictement convexe en $\mathbf q$~; le hessien a pour valeurs propres $\mathcal V''$ le long de $\mathbf q$ et $\mathcal V'/|\mathbf q|$ en travers. Le terme $-\mathbf g_b\cdot\mathbf q$ est linéaire, la cohésion est quadratique positive, et $\mathcal A$ est convexe et fermé. $E_0$ est donc strictement convexe, continue et minorée sur $\mathcal A$~: son minimum existe et il est unique.
\item \emph{Le minimum est la loi.} Une variation de densité à charge totale fixée, $\delta\rho$ avec $\int\delta\rho\,dV = 0$, donne la condition de stationnarité $\delta E_0/\delta\rho = \mu$ uniforme, c'est-à-dire une force nette nulle sur chaque élément de charge~:
\begin{equation}
\mathcal V'(|\mathbf q_*|)\,\hat{\mathbf q}_* - \kappa\,\Delta\mathbf q_* = \mathbf g_b .
\end{equation}
Sans cohésion, $\mathcal V'(q_*) = g_b$, d'où $g = g_b + q_*$ avec $q_* = \psi_{\mathrm{ph}}(g)$~: c'est la loi. Comme $\mathcal V'$ diverge en $a_0$, la borne $|\mathbf q| \le a_0$ n'est jamais atteinte. Si la charge disponible ne suffit pas, le minimum suit la loi jusqu'au rayon d'épuisement $r_{\mathrm{ex}}$ et devient newtonien au-delà.
\item \emph{Croissance de l'entropie.} Avec des collisions de deux quanta (annexe~\ref{app:contact}), l'équation cinétique de la charge (Uehling--Uhlenbeck) conserve le nombre $N$, l'énergie $E = K + E_0$ et le moment angulaire, et l'entropie de Bose $S = \int[(1+f)\ln(1+f) - f\ln f]\,d^3x\,d^3p/h^3$ croît, $\dot S \ge 0$, l'égalité n'ayant lieu que pour la distribution de Bose--Einstein (théorème H).
\item \emph{Capacité calorifique positive.} Un gaz autogravitant a une énergie de liaison non bornée et une capacité calorifique négative~: il n'a pas d'état d'entropie maximale. Ici, l'autogravité est compensée par le soutien~; $E_0$ est convexe et minorée par $E_0[\mathbf q_*]$. L'entropie à énergie fixée a donc un maximum, la capacité calorifique est positive, et l'équilibre est stable.
\item \emph{Refroidissement.} La charge étant très dégénérée, l'énergie en excès $E - E_0[\mathbf q_*]$ se loge dans une fraction normale chaude. Ses quanta les plus énergétiques franchissent la marche du domaine et s'évadent, chacun emportant au moins la profondeur de la marche. L'énergie liée décroît, et la température avec elle. Comme $E_0$ est strictement convexe, une suite d'états dont l'énergie tend vers $E_0[\mathbf q_*]$ converge vers $\mathbf q_*$~: le condensat restant porte la loi. Le moment angulaire, conservé, part dans un réseau de tourbillons sans effet sur la loi.
\end{enumerate}
La loi est donc l'attracteur global de la charge polarisée~: unique, stable et atteint \st{D}. Les conditions sont chiffrées en annexe~\ref{app:charge}~: charge collisionnelle ($mc^2 \gtrsim 6\times10^{-3}\,\mathrm{eV}$), fuite plus rapide que l'âge des galaxies ($mc^2 \lesssim 1{,}2\times10^{-2}\,\mathrm{eV}$) et temps de redistribution d'au moins $\sqrt{2r^3/GM_b}$, ce qui installe la loi jusqu'à $\sim150\,\mathrm{kpc}$ dans la Voie lactée en un temps de Hubble \st{C}.

\subsection{Domaine polarisable borné}\label{sec:conservation}""")


# --- split the long last line of L_II (larger font)
rep(r"|D\mathbf X|^2, \qquad \mathbf X \equiv \Pv + \sum_k\lambda_k\,\mathbf P_{c,k} .",
    r"|D\mathbf X|^2, \\ &\mathbf X \equiv \Pv + \sum_k\lambda_k\,\mathbf P_{c,k} .")

# --- essential equations: larger font
for a in ["\\mathcal{L}_{\\mathrm{I}} = \\frac{P}{2}R", r"\mathcal{L}_{\mathrm{II}} =\;&", "\\mathcal U_1(p) \\equiv 4\\pi G\\,U_1(p)",
          "\\mathrm{i}\\hbar\\,\\partial_t\\psi = ", "g_N = 2B\\big(y - \\Dtl(y)\\big)",
          "\\Big|\\int_\\Omega (|\\Psi|^2 - \\bar\\rho)\\,dV\\Big|"]:
    essential(a)

open(F, "w", encoding="utf-8").write(s)
print("ok")
