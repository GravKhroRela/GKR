"""C3 scoring from the outputs (numbers copied from out_q3.txt, out_q3_coll_*.txt). rho150 in 1e8 Msun/kpc^3."""
obs = dict(UMi=(1.53,.35,.32), Draco=(2.36,.29,.29), Sculptor=(1.49,.28,.23), Sextans=(1.28,.34,.29), LeoI=(1.77,.33,.34), LeoII=(1.84,.17,.16), Carina=(1.16,.20,.22), Fornax=(0.79,.27,.19))
pred = {
 "NFW a la chute (analytique)": dict(UMi=2.96, Draco=2.04, Sculptor=3.11, Sextans=1.78, LeoI=2.07, LeoII=1.47, Carina=1.26, Fornax=2.84),
 "controle poussiere (code)":   dict(UMi=1.70, Draco=1.37, Sculptor=2.02, Sextans=1.30, LeoI=1.52, LeoII=1.12, Carina=0.87, Fornax=1.41),
 "sans collisions C, apres chute": dict(UMi=1.45, Draco=1.36, Sculptor=1.01, Sextans=1.26, LeoI=1.34, LeoII=1.12, Carina=0.87, Fornax=0.40),
 "sans collisions B (chaleur lat.)": dict(UMi=0.00, Draco=0.00, Sculptor=0.00, Sextans=0.00, LeoI=0.00, LeoII=1.12, Carina=0.87, Fornax=0.19),
 "thermalise -> effondrement eps=0.3": dict(UMi=360.7, Draco=173.5, Sculptor=491.4, Sextans=172.6, LeoI=448.2, LeoII=45.2, Carina=1.26, Fornax=126.4),
 "thermalise -> effondrement eps=0.5": dict(UMi=179.8, Draco=164.3, Sculptor=85.5, Sextans=165.5, LeoI=121.7, LeoII=97.5, Carina=1.26, Fornax=41.7),
}
for k, d in pred.items():
    zs = []
    for n, (o, ep, em) in obs.items():
        p = d[n]; zs.append((p - o) / (ep if p > o else em))
    ok = sum(abs(z) <= 2 for z in zs)
    print(f"{k:38s} " + " ".join(f"{z:+7.1f}" for z in zs) + f"  -> {ok}/8 within 2 sigma")
print("order: " + " ".join(obs))
