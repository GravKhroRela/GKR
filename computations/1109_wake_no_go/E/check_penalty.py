# Numerical check of the linear response with a law-residual penalty -(eta/8 pi G)|R|^2
import numpy as np
def resp(k,G,rho0,nu,eta,drb,drc):
    A=np.array([[-eta*1j*k,-k**2,0],[0,0,-k**2],[1,1j*k,-(1+nu)*1j*k]],complex)
    b=np.array([4*np.pi*G*(drb+drc),4*np.pi*G*drc,0],complex)
    R,dPhi,dpsi=np.linalg.solve(A,b)
    return -rho0*1j*k*(1+eta*(1+nu))*R, -k**2*dPhi/(4*np.pi*G)
for eta in (0,1,10,1e3,1e6):
    om2=-(resp(0.7,1,1,0.2,eta,0,1)[0]).real
    print(eta, om2, 4*np.pi*0.2*(1+eta+eta*0.2)/(1+eta), resp(0.7,1,1,0.2,eta,1,0)[1].real)
