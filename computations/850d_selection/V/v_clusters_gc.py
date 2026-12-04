# Study 851 (clusters and protected systems under F2') -- estimate : Pal 14 and NGC 2419 in the soft domain of the Milky Way
import math
exec(open("v_850d.py").read().split("\nfor lM in")[0])
def nu(gN): g,_=law(gN); return g/gN
def mu_of_g(g):
    lo,hi=g*1e-8,g
    for _ in range(200):
        m=math.sqrt(lo*hi)
        if law(m)[0]<g: lo=m
        else: hi=m
    return lo/g
Mmw=6e10*MS
for nom,dist,sigN,obs,err,gint_a0 in (('Pal 14',70,0.57,0.38,0.12,0.014),('NGC 2419',95,4.80,4.2,0.3,0.9)):
    r=dist*KPC; ge,_=law(G*Mmw/r**2)
    mu=mu_of_g(ge); eps=1e-3; L=(math.log(mu_of_g(ge*(1+eps)))-math.log(mu))/math.log(1+eps)
    Geff=0.5+math.atan(math.sqrt(max(L,1e-9)))/(2*mu*math.sqrt(max(L,1e-9)))
    gintN=gint_a0*A0
    if gintN < 0.3*ge: s=sigN*math.sqrt(Geff); reg='external field dominant'
    else: s=sigN*math.sqrt(nu(gintN)); reg='internal field dominant'
    print(f'{nom}: g_e = {ge/A0:.3f} a0 ; mu_e = {mu:.3f} ; L_e = {L:.2f} ; G_eff/G = {Geff:.2f} ; {reg} ; soft sigma = {s:.2f} km/s contre {obs} +- {err} ({(s-obs)/err:+.1f} sigma) ; frozen (treatise) {sigN} ({(sigN-obs)/err:+.1f} sigma)')
