import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs
from scipy.integrate import simpson
from scipy.optimize import minimize
WL=1.55; LWL=2*np.pi/WL
def setupA(wx_keV=10., wx_um=1.0, Tx_fs=25., wL_lam=2.0, TL_fs=30., WL_J=(1.5,1.5), Nx=1e12, disp='exact', pm='vector',
           c1=bs.C1_QED, c2=bs.C2_QED, offs=None):
    """crossed-beam planar scenario of Ahmadiniaz et al. (theta1=0, theta2=pi): XFEL along +y, laser 1 along +x, laser 2 along -x;
    side peak k_out = k_in + k1 - k2 (absorb from 1, emit into 2)."""
    offs=offs or {}
    wx=wx_keV*1e3
    Tf=lambda t: bs.fs(t)/np.sqrt(2*np.log(2))
    X=bs.Beam([0,1,0],wx,[0,0,1],bs.um(wx_um),Tf(Tx_fs),dispersion=disp,polmodel=pm,x0=offs.get('xX',(0,0,0)),t0=offs.get('tX',0.))
    L1=bs.Beam([1,0,0],WL,[0,0,1],wL_lam*LWL,Tf(TL_fs),dispersion=disp,polmodel=pm,x0=offs.get('x1',(0,0,0)),t0=offs.get('t1',0.))
    L2=bs.Beam([-1,0,0],WL,[0,0,1],wL_lam*LWL,Tf(TL_fs),dispersion=disp,polmodel=pm,x0=offs.get('x2',(0,0,0)),t0=offs.get('t2',0.))
    X.set_energy(Nx*wx); L1.set_energy(WL_J[0]*bs.J_TO_EV); L2.set_energy(WL_J[1]*bs.J_TO_EV)
    col=bs.Collision(X,L1,L2,c1=c1,c2=c2)
    # polarization bases following Ahmadiniaz Eq.(A3) with theta1=0, theta2=pi:  e = sin(a) s + cos(a) z
    th1,th2=0.0,np.pi
    s1=np.array([np.sin(th1),-np.cos(th1),0.]); s2=np.array([-np.sin(th2),np.cos(th2),0.]); z=np.array([0,0,1.])
    bases=([np.array([1.,0,0]),z],[s1,z],[s2,z])      # (sin-coefficient, cos-coefficient) components
    return col,bases,X,L1,L2
def peak_grid(col,X,L1,L2,nang=15,half=None,nw=13,nsig=5):
    kc=X.kvec+L1.kvec-L2.kvec; nc=kc/np.linalg.norm(kc)
    # local angles: a along x-tilt (in plane), b along z (out of plane)
    ex=np.cross([0,0,1.],nc); ex/=np.linalg.norm(ex); ez=np.cross(nc,ex)
    sig_ang=np.sqrt(2/X.wa**2+2/L1.wa**2+2/L2.wa**2)/X.w0     # rough angular std of the peak
    if half is None: half=5*sig_ang
    a=np.linspace(-half,half,nang); A,B=np.meshgrid(a,a,indexing='ij')
    n=nc+A[...,None]*ex+B[...,None]*ez; n/=np.linalg.norm(n,axis=-1)[...,None]
    n=n.reshape(-1,3)
    # outgoing polarization basis ~ (x, z) of Ahmadiniaz (A3): eout=(sin aout,0,cos aout)
    zz=np.array([0,0,1.]); eo2=zz-(n@zz)[:,None]*n; eo2/=np.linalg.norm(eo2,axis=1)[:,None]   # ~ z (cos-part)
    eo1=np.cross(eo2,n)          # ~ x direction (sin-part); sign: eo2 x n
    pols=np.stack([eo1,eo2],1)
    sw=np.sqrt(1/X.T**2+1/L1.T**2+1/L2.T**2)
    w4=np.linalg.norm(kc)+np.linspace(-nsig,nsig,nw)*sw
    dA=(a[1]-a[0])**2
    return n,pols,w4,dA,sig_ang
def tensor_yield(col,bases,X,L1,L2,nang=15,nw=13,no=7,ni=6,half=None):
    """M[(i,j,k),(i',j',k')] = sum_p Int dOmega dw4 w4^2/(2pi)^3 S_ijk,p S*_i'j'k',p  (8x8)."""
    n,pols,w4,dA,sa=peak_grid(col,X,L1,L2,nang,half,nw)
    acc=np.zeros((len(w4),8,8),complex); tot_dir=[]
    for iw,w in enumerate(w4):
        S=bs.amplitude_nested(col,n*w,pols,n_out=no,n_in=ni,pol_bases=bases)   # (Nd,2,2,2,P)
        S=S.reshape(len(n),8,2)
        acc[iw]=w**2/(2*np.pi)**3*np.einsum('dap,dbp->ab',S,np.conj(S))*dA
    M=simpson(acc,x=w4,axis=0)
    return M
def coeffs(ain,a1,a2):
    cin=np.array([np.sin(ain),np.cos(ain)]); c1_=np.array([np.sin(a1),np.cos(a1)]); c2_=np.array([np.sin(a2),np.cos(a2)])
    return np.einsum('i,j,k->ijk',cin,c1_,c2_).ravel()
def Ntot(M,ain,a1,a2):
    c=coeffs(ain,a1,a2); return float(np.real(c@M@c))
def find_null(M,D=0.3,c1=bs.C1_QED,c2=bs.C2_QED):
    S0=np.arccos(abs(c1-c2)/(c1+c2))
    f=lambda p: Ntot(M,p[1],(p[0]+D)/2,(p[0]-D)/2)
    r=minimize(f,[S0,-D/2],method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-40,'maxiter':5000})
    # reference: maximum over Sigma at optimal-ish ain
    ref=max(Ntot(M,a,(Sg+D)/2,(Sg-D)/2) for Sg in np.linspace(0,np.pi,61) for a in np.linspace(-np.pi/2,np.pi/2,61))
    return np.degrees(r.x[0]),np.degrees(r.x[1]),r.fun,ref
