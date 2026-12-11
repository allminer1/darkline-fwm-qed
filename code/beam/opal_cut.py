import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, warnings, json; warnings.filterwarnings('ignore')
from opal_focus import cfg, opol, ipol, unit
from scipy.integrate import simpson
from multiprocessing import Pool
V=np.arange(-4,5.01,0.1)
def job(args):
    case,j=args
    col,n4,w4c,T=cfg(case); u,v=bs.perp_basis(n4)
    ws=w4c+np.linspace(-5,5,17)*np.sqrt(3)/T/np.sqrt(2)
    n=unit(n4+np.tan(np.radians(V[j]))*v)
    S=np.array([bs.amplitude_nested(col,(n*w)[None],np.stack([opol(n),ipol(n)])[None],n_out=7,n_in=6)[0] for w in ws])
    return case,j,ws,S
if __name__=='__main__':
    cases=['opal1c','opal3c']
    with Pool(7) as p: res=p.map(job,[(c,j) for c in cases for j in range(len(V))],chunksize=2)
    rows=[]
    for c in cases:
        A=np.zeros((17,len(V),2),complex)
        for cc,j,ws,S in res:
            if cc==c: A[:,j,:]=S; W=ws
        d=(W**2)[:,None,None]/(2*np.pi)**3*np.abs(A)**2; integ=simpson(d,x=W,axis=0)
        i=np.argmin(integ[:,0]); 
        print(json.dumps(dict(case=c,v_min_deg=float(V[i]),depth_o_specint=float(integ[i,0]/integ[:,0].max()),depth_at_w0=float(d[8,:,0].min()/d[8,:,0].max()),
              depth_tot=float((integ[i,0]+integ[i,1])/integ[:,0].max()))),flush=True)
        for j in range(len(V)): rows.append(dict(case=c,v_deg=V[j],rho_o=integ[j,0],rho_i=integ[j,1],rho_o_w0=d[8,j,0]))
    import pandas as pd; pd.DataFrame(rows).to_csv('opal_cone_cuts.csv',index=False)
