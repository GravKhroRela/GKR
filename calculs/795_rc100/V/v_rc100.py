import csv, sys, math
KPC = 3.0857e19
A0 = 1.132e-10
B = 6*A0
def D(y):  # y(sqrt(1+9y^2)-3y), forme stable
    return y/(math.sqrt(1+9*y*y)+3*y)
def g(y):  return B*(2*y - D(y))
def gN(y): return 2*B*(y - D(y))
def resout(gobs):
    lo, hi = 0.0, 1.0
    while g(hi) < gobs: hi *= 2
    for _ in range(200):
        m = 0.5*(lo+hi)
        if g(m) < gobs: lo = m
        else: hi = m
    return 0.5*(lo+hi)
def mediane(v):
    s = sorted(v); n = len(s)
    return s[n//2] if n % 2 else 0.5*(s[n//2-1]+s[n//2])
rows = list(csv.DictReader(open(sys.argv[1], newline='')))
print("lignes:", len(rows))
anom = []
fS, fD, r = [], [], []
for row in rows:
    Re = float(row['Re']); Vc = float(row['Vc']); f = float(row['fDM']); ef = float(row['efDM'])
    if not (0 < f < 1): anom.append((row['id'], 'fDM', f))
    if Re <= 0: anom.append((row['id'], 'Re', Re))
    if Vc <= 0: anom.append((row['id'], 'Vc', Vc))
    if ef <= 0: anom.append((row['id'], 'efDM', ef))
    gobs = (Vc*1e3)**2/(Re*KPC)
    y = resout(gobs)
    assert abs(g(y)-gobs)/gobs < 1e-12
    fs = 1 - gN(y)/gobs
    fS.append(fs); fD.append(f); r.append((f-fs)/ef)
print("anomalies:", anom)
# monotonie de g verifiee sur une grille
ys = [10**(k/100) for k in range(-600, 601)]
print("g croissante sur grille 1e-6..1e6:", all(g(ys[i+1])>g(ys[i]) for i in range(len(ys)-1)))
print("1 mediane f_S   = %.4f" % mediane(fS))
print("2 mediane fDM   = %.4f" % mediane(fD))
print("3 mediane r     = %.4f" % mediane(r))
print("4 chi2_nu       = %.4f" % (sum(x*x for x in r)/100))
print("5 r>2: %d  r<-2: %d" % (sum(x>2 for x in r), sum(x<-2 for x in r)))
print("min/max f_S = %.4f %.4f" % (min(fS), max(fS)))
