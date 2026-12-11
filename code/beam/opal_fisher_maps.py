import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, time, warnings; warnings.filterwarnings('ignore')
from multiprocessing import Pool
X=np.array([1.,0,0]); unit=bs.unit
ipol=lambda n: unit(np.cross(X,n)); opol=lambda n: np.cross(n,ipol(n))
def cfg(var, c1, c2, wscale):
    if var=='1c':
        lam,tau,W12,W3=0.9,20.,119.7,266.; om=1.239841984/lam; f12=f3=om; phi=np.radians(71.5); chi=np.radians(67.79235)
    else:
        lam,tau,W12,W3=0.9,20.,71.82,266.; om=1.239841984/lam; f12=2*om; f3=om; phi=np.radians(57.); chi=np.radians(5.647274)
    n1=np.array([np.cos(phi),np.sin(phi),0]); n2=np.array([np.cos(phi),-np.sin(phi),0])
    P=f12*(n1+n2); E=2*f12; psi=np.arccos((P@P+f3**2-(E-f3)**2)/(2*np.linalg.norm(P)*f3))
    n3=np.array([np.cos(psi),np.sin(psi)*np.cos(chi),np.sin(psi)*np.sin(chi)])
    k4=f12*n1+f12*n2-f3*n3; n4=unit(k4); w4c=np.linalg.norm(k4)
    T=bs.fs(tau)/np.sqrt(2*np.log(2)); w=lambda f: wscale*2*(1.239841984/f)*2.0/np.pi
    b1=bs.Beam(n1,f12,ipol(n1),bs.um(w(f12)),T); b2=bs.Beam(n2,f12,ipol(n2),bs.um(w(f12)),T); b3=bs.Beam(n3,f3,opol(n3),bs.um(w(f3)),T)
    for b,Wj in zip((b1,b2,b3),(W12,W12,W3)): b.set_energy(Wj*bs.J_TO_EV)
    return bs.Collision(b1,b2,b3,c1=c1,c2=c2),n4,w4c,T
NA=25; AG=np.linspace(-np.tan(np.radians(30.)),np.tan(np.radians(30.)),NA); NW=11
RUNS={'S10':(1.0,0.0,1.0),'S01':(0.0,1.0,1.0),'wm':(bs.C1_QED,bs.C2_QED,0.95),'wp':(bs.C1_QED,bs.C2_QED,1.05)}
def row(args):
    var,run,i=args; c1,c2,ws=RUNS[run]
    col,n4,w4c,T=cfg(var,c1,c2,ws); u,v=bs.perp_basis(n4)
    ns=np.array([unit(n4+AG[i]*u+b*v) for b in AG]); pols=np.array([opol(n) for n in ns])
    W=w4c+np.linspace(-5,5,NW)*np.sqrt(3)/T/np.sqrt(2)
    S=np.array([bs.amplitude_nested(col,ns*w,pols,n_out=7,n_in=6)[:,0] for w in W])   # (NW,NA)
    return var,run,i,W,S
if __name__=='__main__':
    t0=time.time(); jobs=[(v,r,i) for v in ('1c','3c') for r in RUNS for i in range(NA)]
    with Pool(6) as p: res=p.map(row,jobs,chunksize=1)
    out={'AG':AG}
    for v in ('1c','3c'):
        for r in RUNS:
            A=np.zeros((NW,NA,NA),complex)
            for vv,rr,i,W,S in res:
                if vv==v and rr==r: A[:,i,:]=S; out[f'W_{v}']=W
            out[f'{v}_{r}']=A
    np.savez('opal_fisher_maps.npz',**out); print('done',time.time()-t0)
