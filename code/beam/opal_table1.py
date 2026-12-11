import os, sys; sys.path.append(os.getcwd())
import numpy as np, beam_sim as bs, time, warnings, json; warnings.filterwarnings('ignore')
from multiprocessing import Pool
from scipy.integrate import simpson
unit=bs.unit; Z=np.array([0,0,1.])
def opal_pol(k,xi):
    e1=unit(np.cross(np.cross(Z,k),k)); e2=unit(np.cross(Z,k)); return np.cos(np.radians(xi))*e1+np.sin(np.radians(xi))*e2
def sphv(th,ph): th,ph=np.radians(th),np.radians(ph); return np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])
lam=0.9; om=1.239841984/lam; T=bs.fs(20.)/np.sqrt(2*np.log(2)); w0=1.349/np.sqrt(2*np.log(2))
n1,n2,n3=sphv(90,71.5),sphv(90,-71.5),sphv(18.5,0)
def setup(polmodel='vector'):
    bb=[bs.Beam(n,om,opal_pol(n,xi),bs.um(w0),T,polmodel=polmodel) for n,xi in ((n1,315),(n2,135),(n3,45))]
    for b,W in zip(bb,(119.7,119.7,266.0)): b.set_energy(W*bs.J_TO_EV)
    return bs.Collision(*bb),bb
NA=25; AG=np.linspace(-np.tan(np.radians(30.)),np.tan(np.radians(30.)),NA); NW=13
def row(args):
    pm,i=args; col,bb=setup(pm)
    k4=om*(n1+n2-n3); n4=unit(k4); w4c=np.linalg.norm(k4); u,v=bs.perp_basis(n4)
    ns=np.array([unit(n4+AG[i]*u+b*v) for b in AG])
    e_a=np.array(bs.perp_basis(n)[0] for n in ns) if False else None
    pols=np.stack([np.array([bs.perp_basis(n)[0] for n in ns]),np.array([bs.perp_basis(n)[1] for n in ns])],1)
    W=w4c+np.linspace(-5,5,NW)*np.sqrt(3)/T/np.sqrt(2)
    out=np.array([w**2/(2*np.pi)**3*np.sum(np.abs(bs.amplitude_nested(col,ns*w,pols,n_out=7,n_in=6))**2,-1) for w in W])
    return pm,i,W,out
if __name__=='__main__':
    t0=time.time()
    col,bb=setup()
    # intensity conventions: E0 is the peak field amplitude at focus (paraxial normalization of the spectrum)
    for b,lab in zip(bb,('L1','L2','L3')):
        E0Vm=bs.field_to_Vm(b.E0); I_avg=0.5*2.99792458e8*8.8541878128e-12*E0Vm**2*1e-4   # W/cm^2, cycle-averaged
        print(json.dumps(dict(beam=lab,E0_V_per_m=E0Vm,I_cycleavg_Wcm2=I_avg,I_E0sq_Wcm2=2*I_avg)),flush=True)
    jobs=[(pm,i) for pm in ('vector','paraxial') for i in range(NA)]
    with Pool(2) as p: res=p.map(row,jobs,chunksize=1)
    dO=(AG[1]-AG[0])**2/(1+AG[:,None]**2+AG[None,:]**2)**1.5
    ang=np.degrees(np.arctan(np.sqrt(AG[:,None]**2+AG[None,:]**2)))
    for pm in ('vector','paraxial'):
        M=np.zeros((NW,NA,NA))
        for p_,i,W,out in res:
            if p_==pm: M[:,i,:]=out; WW=W
        rho=simpson(M,x=WW,axis=0)
        N30=(rho*dO*(ang<=30)).sum()
        spec=simpson((M*dO[None]*(ang<=30)[None]).sum((1,2))*0+0,x=WW) if False else None
        Nw=(M*dO[None]*(ang<=30)[None]).sum((1,2)); Em=np.sum(Nw*WW)/np.sum(Nw); Es=np.sqrt(np.sum(Nw*(WW-Em)**2)/np.sum(Nw))
        # angle containing 50/90%
        order=np.argsort(ang.ravel()); c=np.cumsum((rho*dO).ravel()[order]); c/=c[-1]
        a50=ang.ravel()[order][np.searchsorted(c,0.5)]; a90=ang.ravel()[order][np.searchsorted(c,0.9)]
        print(json.dumps(dict(model=pm,N_within_30deg=N30,E_mean_eV=Em,E_rms_eV=Es,ang50_deg=a50,ang90_deg=a90,secs=time.time()-t0)),flush=True)
