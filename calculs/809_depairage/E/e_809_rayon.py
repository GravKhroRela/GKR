exec(open('e_809.py').read().split("S=[]")[0])
import glob,os
mins={}
for R in [None,50,100,200,400]:
  qs=[]
  for fn in sorted(glob.glob('donnees/sparc/rotmod/*_rotmod.dat')):
    name=os.path.basename(fn).replace('_rotmod.dat','')
    d=np.loadtxt(fn); r=(d[-1,0] if R is None else R)*kpc
    Mof,vmax=nfw(M200_of(0.5*meta[name]*1e9)); s=vmax/np.sqrt(2)
    qs.append(3*fcd*Mof(r)/(4*np.pi*r**3)/s**3)
  qs=np.array(qs); conv=(1/Ms)*kpc**3*(1e3)**3  # -> Msun kpc^-3 (km/s)^-3
  print("R=",R or "R_last"," Q gal min %.3g med %.3g ; N au-dessus de 1.63e-2 (groupe le plus haut) : %d/175"%(qs.min()*conv,np.median(qs)*conv,np.sum(qs*conv>1.63e-2)))
