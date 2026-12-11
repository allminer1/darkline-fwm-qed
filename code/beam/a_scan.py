import os, sys; sys.path.append(os.getcwd())
from a_core import *
import pandas as pd, time, warnings, json; warnings.filterwarnings('ignore')
from multiprocessing import Pool
def run(c):
    t0=time.time()
    p=dict(wx_keV=10.,wx_um=1.0,wL_lam=2.0,TL_fs=30.,WL_J=(1.5,1.5),Nx=1e12,c1f=1.0,offs={},nang=11,nw=9,no=7,ni=6)
    p.update(c)
    col,bases,X,L1,L2=setupA(p['wx_keV'],p['wx_um'],25.,p['wL_lam'],p['TL_fs'],p['WL_J'],p['Nx'],c1=bs.C1_QED*p['c1f'],offs=p['offs'])
    M=tensor_yield(col,bases,X,L1,L2,nang=p['nang'],nw=p['nw'],no=p['no'],ni=p['ni'])
    S0,ain,Nmin,ref=find_null(M,c1=bs.C1_QED*p['c1f'])
    # yield at the plane-wave-optimal settings and total within +-5 deg of the null
    D=0.3
    out=dict(label=c['label'],wx_keV=p['wx_keV'],wx_um=p['wx_um'],wL_lam=p['wL_lam'],c1f=p['c1f'],offs=json.dumps({k:float(np.ravel(v)[np.argmax(np.abs(np.ravel(v)))]) for k,v in p['offs'].items()}),
             nang=p['nang'],nw=p['nw'],n_out=p['no'],Sigma0_deg=S0,ain_deg=ain,bias_deg=S0-np.degrees(np.arccos(3/11)),N_min=Nmin,N_max=ref,depth=Nmin/ref,secs=time.time()-t0)
    np.save(f"Amat_{c['label']}.npy",M)
    print(out,flush=True); return out
cfgs=[dict(label='base'),dict(label='conv_hi',nang=15,nw=13),dict(label='conv_nested9',no=9,ni=8),
      dict(label='wL=1lam',wL_lam=1.0,no=9,ni=8),dict(label='wL=4lam',wL_lam=4.0),dict(label='wx=3um',wx_um=3.0),
      dict(label='E=9keV',wx_keV=9.),dict(label='E=12keV',wx_keV=12.),dict(label='c1x1.01',c1f=1.01),
      dict(label='t1=10fs',offs={'t1':bs.fs(10.)}),dict(label='x1_z=0.25wL',offs={'x1':(0.,0.,0.25*2*LWL)}),dict(label='xX_x=0.5um',offs={'xX':(bs.um(0.5),0.,0.)}),
      dict(label='ELI-like 2x243J',WL_J=(243.,243.))]
if __name__=='__main__':
    with Pool(7) as p: rows=p.map(run,cfgs,chunksize=1)
    pd.DataFrame(rows).to_csv('scan_A.csv',index=False); print('done')
