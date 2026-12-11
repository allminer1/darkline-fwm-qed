import os, sys; sys.path.append(os.getcwd())
import numpy as np, pandas as pd, time, warnings; warnings.filterwarnings('ignore')
import beam_sim as bs
def gkk_setup(mu, thcol_deg=160., disp='irl', pm='paraxial', Wj=25.0, tauF=25.0):
    w0=1.55; lw=2*np.pi/w0; tau=2*np.sqrt(np.log(2))*bs.fs(tauF); T=tau/2
    th=np.radians(thcol_deg); k2=np.array([np.sin(th),0,np.cos(th)])
    probe=bs.Beam([0,0,1],w0,[1,0,0],mu*lw,T,dispersion=disp,polmodel=pm)
    pump=bs.Beam(k2,w0,[0,1,0],lw,T,dispersion=disp,polmodel=pm)
    W=Wj*bs.J_TO_EV; probe.set_energy(W); pump.set_energy(W)
    return probe,pump,w0,lw,W
def rho_bg(mu,th,ph,thcol,w0,lw,W):
    N0=lw**2*w0*W/(2*np.pi); n_,_,_=bs.sph(th,ph); t1=np.arccos(np.clip(n_[:,2],-1,1))
    thc=np.radians(thcol); k2=np.array([np.sin(thc),0,np.cos(thc)]); t2=np.arccos(np.clip(n_@k2,-1,1))
    return mu**2*N0*np.exp(-0.5*w0**2*lw**2*mu**2*t1**2)+N0*np.exp(-0.5*w0**2*lw**2*t2**2)
mu=5.5; thcol=160.; dth=1.0; dph=6.0
thv=np.arange(dth/2,45,dth); phv=np.arange(dph/2,180,dph)
TH,PH=np.meshgrid(np.radians(thv),np.radians(phv),indexing='ij'); th=TH.ravel(); ph=PH.ravel()
n_,et,ep=bs.sph(th,ph); pols=np.stack([et,ep],1); dOm=2*np.sin(th)*np.radians(dth)*np.radians(dph)
rows=[]
for disp,pm,meth,no,ni in [('irl','paraxial','gh',1,1),('exact','paraxial','nested',7,6),('exact','vector','nested',7,6),('exact','vector','nested',9,8)]:
    t0=time.time()
    probe,pump,w0,lw,W=gkk_setup(mu,thcol,disp,pm); col=bs.Collision(probe,pump,pump)
    w4g=np.linspace(w0-0.15,w0+0.15,15)
    if meth=='gh': rs=bs.dN_dOmega(col,n_,pols,w4g,n=1).sum(1)
    else: rs=bs.dN_dOmega(col,n_,pols,w4g,method='nested',n_out=no,n_in=ni).sum(1)
    rb=rho_bg(mu,th,ph,thcol,w0,lw,W); m=rs>=rb
    rows.append(dict(model=f'{disp}/{pm}',integrator=f'{meth}({no},{ni})',N_probe_channel_theta_lt_45=np.sum(rs*dOm),N_disc=np.sum(rs*dOm*m),area_disc_over_pi=np.sum(dOm*m)/np.pi,secs=time.time()-t0))
    print(rows[-1],flush=True)
df=pd.DataFrame(rows); df['ratio_tot_to_IRL']=df.N_probe_channel_theta_lt_45/df.N_probe_channel_theta_lt_45[0]; df['ratio_disc_to_IRL']=df.N_disc/df.N_disc[0]
df.to_csv('beyond_paraxial_benchmark_config.csv',index=False); print(df.round(4).to_string())
