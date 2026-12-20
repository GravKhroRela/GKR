"""V1258 - check of the second-order Frank density of a director l=1 tilt, baseline (eps=0) subtracted."""
import numpy as np, importlib.util, sys
src = open('v1_GL.py').read().split('# director l=1 tilt')[1]
exec('import numpy as np\n#' + src.split('for (beta')[0])
base = frank_avg(lambda r: 0*r, lambda r: 0*r, 0.7, eps=0.0)
for (beta, dbeta, lab) in ((lambda r: r**2, lambda r: 2*r, 'beta=r^2'), (lambda r: 1.0 + 0*r, lambda r: 0*r, 'beta=1'),
                           (lambda r: np.sin(r), np.cos, 'beta=sin r'), (lambda r: 1/r, lambda r: -1/r**2, 'beta=1/r (translation)')):
    a = frank_avg(beta, dbeta, 0.7, eps=1e-3)
    print(f'{lab:24s}: [<|grad n|^2>-base]/eps^2 = {(a-base)/1e-6:+.5f} ; (2/3) beta\'^2 = {(2/3)*dbeta(0.7)**2:+.5f}')
