import numpy as np
def gridmin(cost, lo, hi, n=36):
    xs=np.linspace(lo,hi,n); cs=np.array([cost(x) for x in xs]); i=int(np.argmin(cs))
    xs2=np.linspace(xs[max(i-1,0)],xs[min(i+1,n-1)],15); cs2=np.array([cost(x) for x in xs2]); j=int(np.argmin(cs2))
    class R: pass
    r=R(); r.x=xs2[j]; r.fun=cs2[j]; return r
