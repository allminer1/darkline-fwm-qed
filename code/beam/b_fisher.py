import os, sys; sys.path.append(os.getcwd())
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.integrate import simpson
def load(path='b_maps.npz'):
    d=np.load(path); return d
def solid(TH,BE):
    dth=np.radians(TH[1]-TH[0]); dbe=np.radians(BE[1]-BE[0])
    w=np.cos(np.radians(BE))*dth*dbe; w=np.where(BE==0,w,2*w)   # beta>0 rows stand for +-beta
    return np.broadcast_to(w,(len(TH),len(BE)))
def binned(m, W4, TH, BE, resolved, pol, det_sigma_deg=0.0):
    """expected photons per bin (per shot) for density map m[w4,th,be,pol]: returns array (bins,)"""
    dO=solid(TH,BE)
    x = m[...,0] if pol=='o' else (m[...,0]+m[...,1])
    if det_sigma_deg>0:
        s=det_sigma_deg/(TH[1]-TH[0])
        # reflect in beta (symmetric) for the filter
        full=np.concatenate([x[:,:,:0:-1],x],axis=2)
        full=gaussian_filter(full,sigma=(0,s,s),mode='constant')
        x=full[:,:,len(BE)-1:]
    if resolved:
        dw=np.gradient(W4)[:,None,None]
        return (x*dw*dO[None]).ravel()
    return (simpson(x,x=W4,axis=0)*dO).ravel()
def fisher(maps, W4, TH, BE, scaleK=1.0, resolved=False, pol='o', nuis_w=False, det=0.0, bg_frac=0.0, window=None):
    mu0=binned(maps['base'],W4,TH,BE,resolved,pol,det)*scaleK
    dlnr=np.log(1.01/0.99)
    dr=(binned(maps['rp'],W4,TH,BE,resolved,pol,det)-binned(maps['rm'],W4,TH,BE,resolved,pol,det))*scaleK/dlnr
    dw=(binned(maps['wp'],W4,TH,BE,resolved,pol,det)-binned(maps['wm'],W4,TH,BE,resolved,pol,det))*scaleK/0.2   # per lambda
    mask=np.ones_like(mu0,bool)
    if window is not None:
        thb=np.broadcast_to(TH[:,None],(len(TH),len(BE)))
        m2=(np.abs(thb-window[0])<=window[1]).ravel()
        mask=np.tile(m2,len(W4)) if resolved else m2
    bg=bg_frac*mu0.max()
    mu=mu0+bg
    J=[dr,mu0] + ([dw] if nuis_w else [])      # d mu/d lnr, d mu/d lnK (=mu0), d mu/d w12
    J=np.array(J)[:,mask]; muv=mu[mask]
    F=(J/muv)@J.T
    cov=np.linalg.inv(F)
    Nsig=mu0[mask].sum()
    return dict(N_signal=Nsig, sigma_lnr=np.sqrt(cov[0,0]), sigma_lnr_sqrtN=np.sqrt(cov[0,0]*Nsig),
                sigma_w12_lam=(np.sqrt(cov[2,2]) if nuis_w else np.nan))
