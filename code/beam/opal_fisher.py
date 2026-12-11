import os, sys; sys.path.append(os.getcwd())
import numpy as np, pandas as pd, beam_sim as bs
from scipy.integrate import simpson
d=np.load('opal_fisher_maps.npz'); AG=d['AG']
dO=(AG[1]-AG[0])**2/(1+AG[:,None]**2+AG[None,:]**2)**1.5
ang=np.degrees(np.arctan(np.sqrt(AG[:,None]**2+AG[None,:]**2))); inside=ang<=30
r=bs.C1_QED/bs.C2_QED; c2=bs.C2_QED
rows=[]
for v in ('1c','3c'):
    W=d[f'W_{v}']; S10=d[f'{v}_S10']; S01=d[f'{v}_S01']
    S=c2*(r*S10+S01); dS=c2*r*S10                      # dS/dln r at fixed c2 (overall c2 absorbed by K)
    pre=(W**2/(2*np.pi)**3)[:,None,None]
    dens=pre*np.abs(S)**2; ddens=pre*2*np.real(np.conj(S)*dS)
    dw_=lambda m: (pre*np.abs(d[f'{v}_{m}'])**2)
    dws=(dw_('wp')-dw_('wm'))/0.10                       # per unit fractional waist scale
    dWg=np.gradient(W)[:,None,None]
    for resolved in (False,True):
        if resolved:
            mu=(dens*dWg*dO)[:,inside].ravel(); jr=(ddens*dWg*dO)[:,inside].ravel(); jw=(dws*dWg*dO)[:,inside].ravel()
        else:
            mu=(simpson(dens,x=W,axis=0)*dO)[inside]; jr=(simpson(ddens,x=W,axis=0)*dO)[inside]; jw=(simpson(dws,x=W,axis=0)*dO)[inside]
        N=mu.sum(); keep=mu>0
        for nuis,prior in (('none (bias modelled)',None),('waist scale, 5% prior',0.05),('waist scale, free',np.inf)):
            J=[jr,mu] + ([jw] if prior is not None else [])
            J=np.array(J)[:,keep]; F=(J/mu[keep])@J.T
            if prior is not None and np.isfinite(prior): F[2,2]+=1/prior**2
            cov=np.linalg.inv(F)
            rows.append(dict(variant=v,spectrally_resolved=resolved,nuisance=nuis,N_o_per_shot=N,
                             sigma_lnr_per_shot=np.sqrt(cov[0,0]),sigma_lnr_sqrtN=np.sqrt(cov[0,0]*N),
                             sigma_waist_frac=(np.sqrt(cov[2,2]) if prior is not None else np.nan)))
df=pd.DataFrame(rows); df.to_csv('opal_fisher.csv',index=False); print(df.round(4).to_string())
