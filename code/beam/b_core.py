import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs
from scipy.integrate import simpson
from scipy.optimize import brentq
W0=1.55; LW=2*np.pi/W0
TFWHM=25.0
TH0=np.arccos(1/np.sqrt(7))
def T_of(tfwhm): return bs.fs(tfwhm)/np.sqrt(2*np.log(2))
def setup(w12, Th3_deg, disp='exact', pm='vector', tfwhm=TFWHM, W=(100,100,100), th3c=TH0,
          off=None, eta=None, c1=bs.C1_QED, c2=bs.C2_QED):
    """beams 1,2 counter-propagating along +-z (pol in plane, x), beam 3 in xz-plane at th3c (pol y)."""
    off = off or {}
    eta = eta or {}
    T=T_of(tfwhm)
    p1=np.array([1,0,0],complex)+eta.get(1,0)*np.array([0,1,0]); p2=np.array([1,0,0],complex)+eta.get(2,0)*np.array([0,1,0])
    k3=np.array([np.sin(th3c),0,np.cos(th3c)]); i3=np.cross([0,1,0],k3)
    p3=np.array([0,1,0],complex)+eta.get(3,0)*i3
    w3=2/(W0*np.radians(Th3_deg))
    b1=bs.Beam([0,0,1],W0,p1,w12,T,dispersion=disp,polmodel=pm,x0=off.get('x1',(0,0,0)),t0=off.get('t1',0.))
    b2=bs.Beam([0,0,-1],W0,p2,w12,T,dispersion=disp,polmodel=pm,x0=off.get('x2',(0,0,0)),t0=off.get('t2',0.))
    b3=bs.Beam(k3,W0,p3,w3,T,dispersion=disp,polmodel=pm,x0=off.get('x3',(0,0,0)),t0=off.get('t3',0.))
    for b,Wj in zip((b1,b2,b3),W): b.set_energy(Wj*bs.J_TO_EV)
    return bs.Collision(b1,b2,b3,c1=c1,c2=c2)
def dirs(thetas, beta=0.0):
    thetas=np.atleast_1d(thetas); beta=np.broadcast_to(beta,thetas.shape)
    k3=np.stack([np.sin(thetas)*np.cos(beta), np.sin(beta), np.cos(thetas)*np.cos(beta)],-1)
    n=-k3
    y=np.array([0,1.,0]); eo=y-(n@y)[:,None]*n; eo/=np.linalg.norm(eo,axis=1)[:,None]
    ei=np.cross(n,eo)
    return n, np.stack([eo,ei],1)
def w4grid(tfwhm=TFWHM, nsig=5, npts=17):
    s=1/T_of(tfwhm)
    return np.linspace(W0-nsig*s,W0+nsig*s,npts)
def density(col, thetas, beta=0.0, n=7, tfwhm=TFWHM, npts=17, nsig=5):
    nd,pols=dirs(thetas,beta)
    return bs.dN_dOmega(col,nd,pols,w4grid(tfwhm,nsig,npts),n=n)   # (N,2): o,i
def zero_monochromatic(col, w4=W0, beta=0.0, n=7, bracket=(50,85)):
    def f(th):
        nd,pols=dirs(np.array([th]),beta); return col.amplitude(nd*w4,pols[:,:1],n=n)[0,0].real
    return np.degrees(brentq(f,np.radians(bracket[0]),np.radians(bracket[1]),xtol=1e-10))
def min_fit(thdeg, rho):
    i=int(np.argmin(rho)); i=min(max(i,1),len(rho)-2)
    x=thdeg[i-1:i+2]; y=rho[i-1:i+2]; a,b,c=np.polyfit(x,y,2); xm=-b/(2*a)
    return xm, c-b*b/(4*a)
