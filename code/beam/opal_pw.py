import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs
from scipy.optimize import brentq
X=np.array([1.,0,0]); unit=bs.unit
ipol=lambda n: unit(np.cross(X,n)); opol=lambda n: np.cross(n,ipol(n))
c1,c2=bs.C1_QED,bs.C2_QED
def pw_amp(phi, chi3, w12=1.0, w3=1.0, c1=c1, c2=c2, analyzer='o'):
    n1=np.array([np.cos(phi),np.sin(phi),0]); n2=np.array([np.cos(phi),-np.sin(phi),0])
    P=w12*(n1+n2); E=2*w12
    # beam 3 on its phase-matching cone about x: angle psi from x solving |P-k3|=E-w3
    cpsi=(P@P+w3**2-(E-w3)**2)/(2*np.linalg.norm(P)*w3); psi=np.arccos(cpsi)
    n3=np.array([np.cos(psi),np.sin(psi)*np.cos(chi3),np.sin(psi)*np.sin(chi3)])
    k1,k2,k3=w12*n1,w12*n2,w3*n3; k4=k1+k2-k3
    assert abs(np.linalg.norm(k4)-(E-w3))<1e-9
    n4=unit(k4); e4=opol(n4) if analyzer=='o' else ipol(n4)
    return bs.planewave_vertex(c1,c2,k1,ipol(n1),k2,ipol(n2),k3,opol(n3),k4,e4).real, np.degrees(psi), n3, n4, n1, n2
# 1c: zero vs phi
for phi in [45,60,71.5]:
    f=lambda c: pw_amp(np.radians(phi),c)[0]
    z=brentq(f,np.radians(40),np.radians(85)); _,psi,n3,n4,n1,n2=pw_amp(np.radians(phi),z)
    print(f'1c phi={phi}: zero chi3={np.degrees(z):.5f} deg; i-channel at zero={pw_amp(np.radians(phi),z,analyzer="i")[0]:.2e}; angle(n4,-n3)={np.degrees(np.arccos(-n4@n3)):.2f}; min angle to forward axes={min(np.degrees(np.arccos(n4@m)) for m in (n1,n2,n3)):.2f}')
# BI: no zero
vals=[pw_amp(np.radians(71.5),np.radians(c),c1=1,c2=1)[0] for c in np.linspace(0,180,361)]
print('BI 1c sign changes:',np.sum(np.diff(np.sign(vals))!=0))
# 3c: 2w,2w,w -> 3w, phi=57
phi=np.radians(57.)
ch=np.radians(np.linspace(0,180,3601)); v=np.array([pw_amp(phi,c,w12=2.0,w3=1.0)[0] for c in ch])
idx=np.where(np.diff(np.sign(v))!=0)[0]
for i in idx:
    z=brentq(lambda c: pw_amp(phi,c,2.0,1.0)[0],ch[i],ch[i+1]); _,psi,n3,n4,n1,n2=pw_amp(phi,z,2.0,1.0)
    print(f'3c zero chi3={np.degrees(z):.4f} deg (beam-3 cone angle psi={psi:.3f} from x); angle(n4,-n3)={np.degrees(np.arccos(-n4@n3)):.2f}; angle(n4,n2)={np.degrees(np.arccos(n4@n2)):.2f}, (n4,n1)={np.degrees(np.arccos(n4@n1)):.2f}')
vb=np.array([pw_amp(phi,c,2.0,1.0,c1=1,c2=1)[0] for c in ch]); print('BI 3c sign changes:',np.sum(np.diff(np.sign(vb))!=0))
# sensitivities dchi/dlnr
for lab,(w12,w3,ph,z0) in {'1c':(1.,1.,np.radians(71.5),np.radians(67.79)),'3c':(2.,1.,phi,np.radians(5.65))}.items():
    zz=[brentq(lambda c: pw_amp(ph,c,w12,w3,c1=c1*f)[0],z0-0.3,z0+0.3) for f in (0.99,1.01)]
    print(lab,'dchi0/dlnr [deg] =',np.degrees(zz[1]-zz[0])/np.log(1.01/0.99))
