import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, warnings, json; warnings.filterwarnings('ignore')
from multiprocessing import Pool
from scipy.integrate import simpson
import opal_fisher_maps as ofm
class BeamPar(bs.Beam):
    """spectral weight in k_par (sensitivity-track convention) on the exact light cone."""
    def spectrum(self, q):
        Om=self.Omega(q); kpar=q@self.k; qa=q@self.u1; qb=q@self.u2
        logamp=-(qa**2*self.wa**2+qb**2*self.wb**2)/4-(kpar-self.w0)**2*self.T**2/4
        phase=-(q@self.x0)+Om*self.t0
        return self.E0*np.pi*self.wa*self.wb*np.sqrt(np.pi)*self.T*np.exp(logamp+1j*phase)
NA=15; AG=np.linspace(-np.tan(np.radians(30.)),np.tan(np.radians(30.)),NA)
def row(args):
    mode,i=args
    col,n4,w4c,T=ofm.cfg('1c',bs.C1_QED,bs.C2_QED,1.0)
    if mode=='kpar':
        for b in col.b: b.__class__=BeamPar
        for b,W in zip(col.b,(119.7,119.7,266.)): b.set_energy(W*bs.J_TO_EV)
    u,v=bs.perp_basis(n4); ns=np.array([bs.unit(n4+AG[i]*u+b*v) for b in AG]); pols=np.array([ofm.opol(n) for n in ns])
    W=w4c+np.linspace(-5,5,11)*np.sqrt(3)/T/np.sqrt(2)
    out=np.array([w**2/(2*np.pi)**3*np.abs(bs.amplitude_nested(col,ns*w,pols,n_out=7,n_in=6)[:,0])**2 for w in W])
    return mode,i,W,out
if __name__=='__main__':
    with Pool(7) as p: res=p.map(row,[(m,i) for m in ('absk','kpar') for i in range(NA)],chunksize=1)
    dO=(AG[1]-AG[0])**2/(1+AG[:,None]**2+AG[None,:]**2)**1.5
    for m in ('absk','kpar'):
        M=np.zeros((11,NA,NA))
        for mm,i,W,out in res:
            if mm==m: M[:,i,:]=out; WW=W
        print(json.dumps(dict(spectral_weight=m,N_o=float((simpson(M,x=WW,axis=0)*dO).sum()))),flush=True)
