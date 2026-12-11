import os, sys; sys.path.append(os.getcwd())
import numpy as np, pandas as pd, time, warnings, json; warnings.filterwarnings('ignore')
import beam_sim as bs, b_core as bc
from scipy.optimize import minimize_scalar, brentq
from multiprocessing import Pool
TH0D=np.degrees(bc.TH0)
def dens(col, thd, beta=0.0, tf=25., npts=17, nsig=5, no=7, ni=6, sc=1.0):
    nd,pols=bc.dirs(np.radians(np.atleast_1d(thd)),beta)
    return bs.dN_dOmega(col,nd,pols,bc.w4grid(tf,nsig,npts),method='nested',n_out=no,n_in=ni,scale=sc)
def mono_zero(col, w4, no, ni, sc, lo=55, hi=80):
    def g(t):
        nd,p=bc.dirs(np.radians([t])); return bs.amplitude_nested(col,nd*w4,p[:,:1],n_out=no,n_in=ni,scale=sc)[0,0]
    def f(t): return g(t).real
    try: z=brentq(f,lo,hi,xtol=1e-7); return z, abs(g(z).imag)
    except Exception: 
        r=minimize_scalar(lambda t: abs(g(t))**2,bounds=(lo,hi),method='bounded',options={'xatol':1e-5}); return r.x, np.sqrt(r.fun)
def run(cfg):
    t0=time.time()
    c=dict(w12=2.0, Th3=10., disp='exact', pm='vector', tf=25., W=(100,100,100), off={}, eta={}, c1f=1.0, no=7, ni=6, sc=1.0, npts=17, nsig=5)
    c.update(cfg); lw=bc.LW
    off={}
    for k,v in c['off'].items(): off[k]=v
    col=bc.setup(c['w12']*lw,c['Th3'],c['disp'],c['pm'],c['tf'],c['W'],off=off,eta=c['eta'],c1=bs.C1_QED*c['c1f'])
    kw=dict(tf=c['tf'],npts=c['npts'],nsig=c['nsig'],no=c['no'],ni=c['ni'],sc=c['sc'])
    thg=np.linspace(*c.get('win',(56,80)),13); r=dens(col,thg,**kw)
    peak=r[:,0].max(); th_peak=thg[np.argmax(r[:,0])]
    i=np.argmin(r[:,0]); lo,hi=thg[max(i-1,0)],thg[min(i+1,len(thg)-1)]
    res=minimize_scalar(lambda t: dens(col,t,**kw)[0,0],bounds=(lo,hi),method='bounded',options={'xatol':2e-4})
    tmin=res.x; rmin=res.fun; ri=dens(col,tmin,**kw)[0,1]
    s=1/bc.T_of(c['tf'])
    z0,im0=mono_zero(col,bc.W0,c['no'],c['ni'],c['sc'])
    zp,_=mono_zero(col,bc.W0+2*s,c['no'],c['ni'],c['sc']); zm,_=mono_zero(col,bc.W0-2*s,c['no'],c['ni'],c['sc'])
    out=dict(label=c.get('label',''), group=c.get('group',''), w12_lam=c['w12'], Th3_deg=c['Th3'], model=f"{c['disp']}/{c['pm']}", tfwhm_fs=c['tf'],
             W=str(c['W']), off=json.dumps({k:(list(map(float,v)) if np.ndim(v) else float(v)) for k,v in c['off'].items()}), eta=json.dumps({str(k):str(v) for k,v in c['eta'].items()}),
             c1_factor=c['c1f'], n_out=c['no'], n_in=c['ni'], scale=c['sc'], npts_w=c['npts'],
             theta_min_deg=tmin, bias_deg=tmin-TH0D, rho_min_o=rmin, rho_i_at_min=ri, rho_peak_o=peak, theta_peak_deg=th_peak,
             depth=rmin/peak, depth_tot=(rmin+ri)/peak, theta0_mono_deg=z0, absS_at_mono_zero=im0,
             theta0_mono_wplus2s=zp, theta0_mono_wminus2s=zm, secs=time.time()-t0)
    print(out['label'], round(tmin,4), f"{rmin/peak:.2e}", round(out['secs']), flush=True)
    return out
if __name__=='__main__':
    name=sys.argv[1]
    cfgs=eval(open(f'cfg_{name}.py').read())
    with Pool(7) as p: rows=p.map(run,cfgs,chunksize=1)
    pd.DataFrame(rows).to_csv(f'scan_{name}.csv',index=False)
    print('done',name)
