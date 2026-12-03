import sys, csv
def lire(p):
    with open(p) as f:
        return {r['name']:r for r in csv.DictReader(l for l in f if not l.startswith('#'))}
a=lire(sys.argv[1]); b=lire(sys.argv[2])
cols=[('logMs_W1','logMs_W1'),('logMs_dec','logMs_dec'),('elogMs_dec','elogMs_dec'),('logMgas','logMgas'),('Vflat','Vflat'),('eVflat','eVflat'),('logMh','logMh'),('elogMh','elogMh')]
n=0;bad=0
for k in a:
    for ca,cb in cols:
        n+=1
        if abs(float(a[k][ca])-float(b[k][cb]))>1e-9: bad+=1; print('ECART',k,ca,a[k][ca],b[k][cb])
print(f"{len(a)} objets, {n} valeurs comparees, {bad} ecarts ; noms identiques : {set(a)==set(b)}")
