"""Recalibrate the putative GCT0247 track on single full detectors.

The archived ITF measurements are used in orbit fits only. These images
are measured at the fixed, exploratory 18-position prediction.
"""
from sky import DATA,norm
from follow import orbit
from direct import get
from decam_measure import measure
from photometry import geometry,zp,standards
from pixels import unproject
from types import SimpleNamespace
import pandas as pd,numpy as np

def get_frame(f,exp,chip,reference,only=False):
    name,band,start,exposure,dest=get(exp,chip)
    t=start+exposure/172800.
    if abs(t-reference)>.002:raise ValueError('midpoint mismatch')
    co,cov,_=f.predict([t],'W84')
    obj=SimpleNamespace(id=name,band=band,mjd=t,pred_ra=co[0,0],pred_dec=co[0,1],exposure=exposure,
                        sigmax=np.sqrt(np.linalg.eigvalsh(cov).max()))
    return measure(obj,filename=dest,return_frame=only)

def reduce(f):
    seed=pd.read_csv(DATA/'hits-gct.csv')
    seed=seed[seed.exp.isin([510296,634011,803341,803700])]
    other=pd.read_csv(DATA/'verification-images.csv')
    allrows=[]
    for r in pd.concat([seed,other],ignore_index=True).itertuples():
        try:
            ans=get_frame(f,r.exp,r.chip,r.mjd)
            allrows.append(ans)
            pd.DataFrame(allrows).to_csv(DATA/'calibrated.csv',index=False)
        except Exception as err:print('skip',r.exp,repr(err)[:135],flush=True)

def calibrate(f):
    d=pd.concat([pd.read_csv(DATA/name) for name in ['calibrated.csv','detectors.csv']],ignore_index=True)
    d['modulus'],d['phase']=geometry(d.mjd.values,f,'W84')
    d=d.sort_values('mjd')
    out=[]
    for r in d.itertuples():
        _,exp,chip=r.id.split('-')
        if r.band not in 'gri':continue
        try:
            fr=get_frame(f,int(exp),chip,r.mjd,True)
            # Fit the effective DECam to PS1 r colour term using local stars.
            fr.d['ra'],fr.d['dec']=unproject(fr.d[['east','north']].values,fr.pred).T
            stars=standards(*np.round(fr.pred,3))
            b,s,scatter,n,local=zp(fr,stars)
            out.append(dict(exp=exp,band=r.band,mjd=r.mjd,sn=r.sn,flux=r.flux,err=r.flux_err,
                            modulus=r.modulus,phase=r.phase,zp=b,slope=s,scatter=scatter,n=n,
                            local=local,apparent=b-2.5*np.log10(r.flux) if r.flux>0 else np.nan))
            pd.DataFrame(out).to_csv(DATA/'detector_photometry.csv',index=False)
        except Exception as err:print('calibration unavailable',r.id,repr(err)[:120],flush=True)

def report():
    d=pd.read_csv(DATA/'detector_photometry.csv')
    print(d.round(4).to_string(index=False))
    for band in ['g','r','i','all']:
        s=d if band=='all' else d[d.band==band]
        if not len(s):continue
        for gr in [.5,.7,.9]:
            scale=10**(-.4*(s.zp+s.slope*(gr-.7)-s.modulus-.14*s.phase))
            w=(s.err*scale)**-2
            flux=np.average(s.flux*scale,weights=w)
            err=1.086/np.sqrt(w.sum())/flux
            hr=-2.5*np.log10(flux)
            hv=hr+.005+.462*gr+.013*gr**2
            diam=1329*10**(-hv/5)
            print(band,'N',len(s),'g-r',gr,'Hr/Hv',round(hr,3),round(hv,3),'formal',round(err,3),
                  'D at .12',round(diam/np.sqrt(.12)),'400 km if pV <=',round((diam/400)**2,4))
if __name__=='__main__':
    f=orbit()
    reduce(f)
    calibrate(f)
    report()
