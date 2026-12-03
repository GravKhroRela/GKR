"""931 E — ajoute à une copie de CLASS v3.4.4 la matière noire couplée au khronon (Audren et al. 2015, éq. 16a, 18, 19),
en jauge synchrone, à l'ordre dominant en alpha (les termes en alpha des équations d'Einstein 22–23 sont omis).
Paramètres lus dans l'environnement (absents = modèle standard) :
  LVDM_Y      Y = F'(1)
  LVDM_CCHI2  c_chi^2
  LVDM_BOA    beta/alpha
  LVDM_B      B = (beta + 3 lambda)/alpha
  LVDM_M2     c_chi^2 k_{Y,0}^2 en Mpc^-2 (terme de masse, divisé par a dans l'éq. 19)
Usage : python patch_lvdm.py <répertoire source CLASS copié>"""
import sys, re
D = sys.argv[1]
def sub(path, old, new, count=1):
    s = open(path).read()
    assert s.count(old) >= 1, (path, old[:60])
    s = s.replace(old, new, count)
    open(path, 'w').write(s)
H = D+'/include/perturbations.h'
sub(H, "  int index_pt_theta_cdm; /**< cdm velocity */",
       "  int index_pt_theta_cdm; /**< cdm velocity */\n  int index_pt_chi;  /**< khronon (LVDM) */\n  int index_pt_chi_prime; /**< khronon derivative (LVDM) */")
P = D+'/source/perturbations.c'
# paramètres globaux
sub(P, '#include "perturbations.h"',
    '#include "perturbations.h"\n#include <stdlib.h>\n'
    'static double lvdm_get(const char *n){const char *v=getenv(n); return v? atof(v):0.;}\n'
    'static int lvdm_on(void){return getenv("LVDM_Y")!=NULL;}\n')
# indices
sub(P, "    class_define_index(ppv->index_pt_theta_cdm,pba->has_cdm && (ppt->gauge == newtonian),index_pt,1); /* cdm velocity */",
       "    class_define_index(ppv->index_pt_theta_cdm,pba->has_cdm && (ppt->gauge == newtonian),index_pt,1); /* cdm velocity */\n"
       "    class_define_index(ppv->index_pt_chi,pba->has_cdm && (ppt->gauge == synchronous) && lvdm_on(),index_pt,1);\n"
       "    class_define_index(ppv->index_pt_chi_prime,pba->has_cdm && (ppt->gauge == synchronous) && lvdm_on(),index_pt,1);")
# copie lors des changements d'approximation
sub(P, """        if (ppt->gauge == newtonian) {
          ppv->y[ppv->index_pt_theta_cdm] =
            ppw->pv->y[ppw->pv->index_pt_theta_cdm];
        }
      }""", """        if (ppt->gauge == newtonian) {
          ppv->y[ppv->index_pt_theta_cdm] =
            ppw->pv->y[ppw->pv->index_pt_theta_cdm];
        }
        if ((ppt->gauge == synchronous) && lvdm_on()) {
          ppv->y[ppv->index_pt_chi] = ppw->pv->y[ppw->pv->index_pt_chi];
          ppv->y[ppv->index_pt_chi_prime] = ppw->pv->y[ppw->pv->index_pt_chi_prime];
        }
      }""")
# contribution de theta_dm = -Y k^2 chi/(1-Y) aux équations d'Einstein (jauge synchrone)
sub(P, """      if (ppt->gauge == newtonian)
        ppw->rho_plus_p_theta = ppw->rho_plus_p_theta + ppw->pvecback[pba->index_bg_rho_cdm]*y[ppw->pv->index_pt_theta_cdm]; // contribution to total perturbed stress-energy
""", """      if (ppt->gauge == newtonian)
        ppw->rho_plus_p_theta = ppw->rho_plus_p_theta + ppw->pvecback[pba->index_bg_rho_cdm]*y[ppw->pv->index_pt_theta_cdm]; // contribution to total perturbed stress-energy
      if ((ppt->gauge == synchronous) && lvdm_on()) {
        double Yl = lvdm_get("LVDM_Y");
        ppw->rho_plus_p_theta += ppw->pvecback[pba->index_bg_rho_cdm]*(-Yl*k*k/(1.-Yl)*y[ppw->pv->index_pt_chi]);
      }
""")
sub(P, """        if (ppt->gauge == newtonian)
          rho_plus_p_theta_m += ppw->pvecback[pba->index_bg_rho_cdm]*y[ppw->pv->index_pt_theta_cdm]; // contribution to [(rho+p)theta]_matter
""", """        if (ppt->gauge == newtonian)
          rho_plus_p_theta_m += ppw->pvecback[pba->index_bg_rho_cdm]*y[ppw->pv->index_pt_theta_cdm]; // contribution to [(rho+p)theta]_matter
        if ((ppt->gauge == synchronous) && lvdm_on()) {
          double Yl = lvdm_get("LVDM_Y");
          rho_plus_p_theta_m += ppw->pvecback[pba->index_bg_rho_cdm]*(-Yl*k*k/(1.-Yl)*y[ppw->pv->index_pt_chi]);
        }
""")
# équations d'évolution
sub(P, """      if (ppt->gauge == synchronous) {
        dy[pv->index_pt_delta_cdm] = -metric_continuity; /* cdm density */
      }""", """      if (ppt->gauge == synchronous) {
        dy[pv->index_pt_delta_cdm] = -metric_continuity; /* cdm density */
        if (lvdm_on()) {
          double Yl = lvdm_get("LVDM_Y"), c2 = lvdm_get("LVDM_CCHI2"), boa = lvdm_get("LVDM_BOA"), Bl = lvdm_get("LVDM_B"), M2 = lvdm_get("LVDM_M2");
          double aa = pvecback[pba->index_bg_a];
          double cH = aa*pvecback[pba->index_bg_H];                       /* conformal Hubble */
          double cHp = aa*aa*pvecback[pba->index_bg_H]*pvecback[pba->index_bg_H] + aa*pvecback[pba->index_bg_H_prime];
          double chi = y[pv->index_pt_chi], chip = y[pv->index_pt_chi_prime];
          double hp = pvecmetric[ppw->index_mt_h_prime], etap = pvecmetric[ppw->index_mt_eta_prime];
          dy[pv->index_pt_delta_cdm] += Yl*k*k/(1.-Yl)*chi;              /* -theta_dm, eq. (16a) with (18) */
          dy[pv->index_pt_chi] = chip;
          dy[pv->index_pt_chi_prime] = -0.5*c2*hp - 2.*boa*etap - 2.*cH*chip
            - ((1.+Bl)*cH*cH + (1.-Bl)*cHp + c2*k*k + M2/aa)*chi;         /* eq. (19) */
        }
      }""")
print('patch appliqué')
