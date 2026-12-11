import os, sys; sys.path.append(os.getcwd())
from a_scan import run, bs, LWL
import pandas as pd
from multiprocessing import Pool
cfgs=[dict(label='c1x1.01',c1f=1.01),dict(label='t1=10fs',offs={'t1':bs.fs(10.)}),dict(label='x1_z=0.25wL',offs={'x1':(0.,0.,0.25*2*LWL)})]
if __name__=='__main__':
    with Pool(3) as p: rows=p.map(run,cfgs,chunksize=1)
    pd.DataFrame(rows).to_csv('scan_A2.csv',index=False); print('done')
