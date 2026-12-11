import os, sys; sys.path.append(os.getcwd())
import numpy as np, warnings, time; warnings.filterwarnings('ignore')
import beam_sim as bs, b_core as bc
from multiprocessing import Pool
TH=np.arange(52,84.01,1.0); BE=np.arange(0,16.01,1.0)
W4=bc.w4grid(25.,5,17)
def row(args):
    tag,w12,c1f,beta=args
    col=bc.setup(w12*bc.LW,10,c1=bs.C1_QED*c1f)
    nd,pols=bc.dirs(np.radians(TH),np.radians(beta))
    out=np.zeros((len(W4),len(TH),2))
    for i,w in enumerate(W4):
        S=bs.amplitude_nested(col,nd*w,pols,n_out=7,n_in=6)
        out[i]=w**2/(2*np.pi)**3*np.abs(S)**2
    return tag,beta,out
if __name__=='__main__':
    cases=[('base',2.0,1.0),('r-',2.0,0.99),('r+',2.0,1.01),('w-',1.9,1.0),('w+',2.1,1.0)]
    jobs=[(t,w,c,b) for (t,w,c) in cases for b in BE]
    t0=time.time()
    with Pool(7) as p: res=p.map(row,jobs,chunksize=1)
    maps={t:np.zeros((len(W4),len(TH),len(BE),2)) for t,_,_ in cases}
    for tag,beta,out in res: maps[tag][:,:,list(BE).index(beta),:]=out
    np.savez('b_maps.npz',TH=TH,BE=BE,W4=W4,**{k.replace('-','m').replace('+','p'):v for k,v in maps.items()})
    print('done',time.time()-t0)
