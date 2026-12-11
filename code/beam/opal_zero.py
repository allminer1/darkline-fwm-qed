import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, warnings, json; warnings.filterwarnings('ignore')
from opal_focus import cfg, opol, ipol, unit
from scipy.optimize import brentq
from multiprocessing import Pool
def job(case):
    col,n4,w4c,T=cfg(case); u,v=bs.perp_basis(n4); out={}
    s=np.sqrt(3)/T/np.sqrt(2)
    for ax,vec in (('u',u),('v',v)):
        def S(a,w=w4c):
            n=unit(n4+np.tan(np.radians(a))*vec); return bs.amplitude_nested(col,(n*w)[None],opol(n)[None],n_out=7,n_in=6)[0,0]
        a=np.linspace(-6,6,25); vals=np.array([S(x) for x in a])
        out[ax+'_maxImRe']=float(np.abs(vals.imag).max()/np.abs(vals.real).max())
        sc=np.where(np.diff(np.sign(vals.real))!=0)[0]
        roots=[brentq(lambda x: S(x).real,a[i],a[i+1],xtol=1e-6) for i in sc]
        out[ax+'_roots_deg']=roots
        if roots:
            r0=roots[np.argmin(np.abs(roots))]
            out[ax+'_roots_w+2s']=[brentq(lambda x: S(x,w4c+2*s).real,r0-2,r0+2,xtol=1e-6)] if np.sign(S(r0-2,w4c+2*s).real)!=np.sign(S(r0+2,w4c+2*s).real) else []
            out[ax+'_roots_w-2s']=[brentq(lambda x: S(x,w4c-2*s).real,r0-2,r0+2,xtol=1e-6)] if np.sign(S(r0-2,w4c-2*s).real)!=np.sign(S(r0+2,w4c-2*s).real) else []
    out['case']=case; print(json.dumps(out),flush=True); return out
if __name__=='__main__':
    with Pool(5) as p: res=p.map(job,['opal1c','opal1c_r+','opal1c_r-','opal3c','eli1c'])
    json.dump(res,open('opal_zero.json','w'),indent=1)
