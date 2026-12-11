"""Q1 control: where does the factor ~2 in halo mass come from? Kravtsov 2018 rows (M200c vs Mvir) x input (M* vs M_b)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
rows = {"M200c": (11.39, -1.618, -1.795, 4.345, 0.619), "Mvir": (11.43, -1.663, -1.750, 4.290, 0.595)}
def Mh(Mx, row):
    LM1, LE, al, de, ga = rows[row]
    f = lambda x: -np.log10(10**(al * x) + 1) + de * (np.log10(1 + np.exp(x)))**ga / (1 + np.exp(10**(-x)))
    return 10**brentq(lambda x: LE + LM1 + f(x - LM1) - f(0) - np.log10(Mx), 9, 16.5)
print("Mb      | M200c(M*) [1104]  M200c(Mb)  Mvir(M*)  Mvir(Mb) [882]  | ratios to 1104 | r_ex for each")
for Mb in [3e9, 1e10, 3e10, 6e10, 1e11, 10**10.2, 10**10.65, 10**10.95, 10**11.25]:
    Ms = H.Mstar_of_Mb(Mb)
    m = [Mh(Ms, "M200c"), Mh(Mb, "M200c"), Mh(Ms, "Mvir"), Mh(Mb, "Mvir")]
    rx = [Inv(Mb, M200=x).rex for x in m]
    print(f"{Mb:.2e} | " + " ".join(f"{x:.2e}" for x in m) + " | " + " ".join(f"{x/m[0]:.2f}" for x in m) + " | " + " ".join(f"{x:5.0f}" for x in rx))
