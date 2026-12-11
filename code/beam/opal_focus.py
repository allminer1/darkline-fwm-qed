import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, time, warnings, json; warnings.filterwarnings('ignore')
from multiprocessing import Pool
X=np.array([1.,0,0]); unit=bs.unit
ipol=lambda n: unit(np.cross(X,n)); opol=lambda n: np.cross(n,ipol(n))
def cfg(case):
    if case.startswith('opal1c') or case.startswith('eli1c'):
        lam,tau,W12,W3=(0.9,20.,119.7,266.) if case.startswith('opal') else (0.81,23.,109.35,243.)
        om=1.239841984/lam; f12=f3=om; phi=np.radians(71.5); chi=np.radians(67.79235)
    else:   # three-colour OPAL: 2w,2w,w -> 3w, phi=57 deg, chi3=5.6473
        lam,tau,W12,W3=0.9,20.,71.82,266.; om=1.239841984/lam; f12=2*om; f3=om; phi=np.radians(57.); chi=np.radians(5.647274)
    n1=np.array([np.cos(phi),np.sin(phi),0]); n2=np.array([np.cos(phi),-np.sin(phi),0])
    P=f12*(n1+n2); E=2*f12; cpsi=(P@P+f3**2-(E-f3)**2)/(2*np.linalg.norm(P)*f3); psi=np.arccos(cpsi)
    n3=np.array([np.cos(psi),np.sin(psi)*np.cos(chi),np.sin(psi)*np.sin(chi)])
    k4=f12*n1+f12*n2-f3*n3; n4=unit(k4); w4c=np.linalg.norm(k4)
    T=bs.fs(tau)/np.sqrt(2*np.log(2)); fnum=2.0
    w=lambda f: 2*(1.239841984/f)*fnum/np.pi      # f/2 waist (um) at that photon energy
    c1f=1.0
    if '_r+' in case: c1f=1.01
    if '_r-' in case: c1f=0.99
    b1=bs.Beam(n1,f12,ipol(n1),bs.um(w(f12)),T); b2=bs.Beam(n2,f12,ipol(n2),bs.um(w(f12)),T); b3=bs.Beam(n3,f3,opol(n3),bs.um(w(f3)),T)
    for b,Wj in zip((b1,b2,b3),(W12,W12,W3)): b.set_energy(Wj*bs.J_TO_EV)
    col=bs.Collision(b1,b2,b3,c1=bs.C1_QED*c1f)
    return col,n4,w4c,T
NA=25; AMAX=np.tan(np.radians(30.)); AG=np.linspace(-AMAX,AMAX,NA)
def row(args):
    case,i=args
    col,n4,w4c,T=cfg(case)
    u,v=bs.perp_basis(n4)
    ns=np.array([unit(n4+AG[i]*u+b*v) for b in AG])
    pols=np.stack([np.array([opol(n) for n in ns]),np.array([ipol(n) for n in ns])],1)
    ws=w4c+np.linspace(-5,5,13)*np.sqrt(3)/T/np.sqrt(2)
    out=np.zeros((len(ws),NA,2))
    for j,w in enumerate(ws):
        S=bs.amplitude_nested(col,ns*w,pols,n_out=7,n_in=6)
        out[j]=w**2/(2*np.pi)**3*np.abs(S)**2
    return case,i,out,ws
if __name__=='__main__':
    cases=sys.argv[1].split(',')
    t0=time.time()
    with Pool(6) as p: res=p.map(row,[(c,i) for c in cases for i in range(NA)],chunksize=1)
    from scipy.integrate import simpson
    dO=(AG[1]-AG[0])**2/(1+AG[:,None]**2+AG[None,:]**2)**1.5
    store={}
    for c in cases:
        M=np.zeros((13,NA,NA,2)); 
        for (cc,i,out,ws) in res:
            if cc==c: M[:,i,:,:]=out; W=ws
        rho=simpson(M,x=W,axis=0)
        No=(rho[...,0]*dO).sum(); Ni=(rho[...,1]*dO).sum()
        store[c.replace('+','p').replace('-','m')]=M; store['ws_'+c.replace('+','p').replace('-','m')]=W
        print(json.dumps(dict(case=c,N_o=No,N_all=No+Ni,min_over_max_o=float(rho[...,0].min()/rho[...,0].max()),secs=time.time()-t0)),flush=True)
    np.savez('opal_maps_'+sys.argv[2]+'.npz',AG=AG,**store)
