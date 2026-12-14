"""Force DECam flux at an orbit from all other facilities and profile colour."""
from prediction import observations,fit
from decam import subset
from decam_measure import measure
from photometry import geometry,zp,standards
from pixels import project,unproject,mad
from sky import DATA,norm
from decam_tests import trial
import numpy as np,pandas as pd

def calibrate():
    raw=observations()
    # The DECam detection is in the table, but explicitly excluded here.
    f=fit(raw[raw.code!='W84'])
    d=pd.read_csv(DATA/'measurements.csv').sort_values('mjd')
    d['modulus'],d['phase']=geometry(d.mjd.to_numpy(),f,'W84')
    pred,_,_=f.predict(d.mjd.values,'W84')
    offsets=np.mgrid[-13:14,-13:14].reshape(2,-1).T*2.5
    offsets=offsets[norm(offsets)>=5.]
    selected=subset()
    result=[]
    for r,co in zip(d.itertuples(),pred):
        row=next(selected[selected.id==r.id].itertuples())
        fr=measure(row,return_frame=True)
        shift=project(co[None],fr.pred)[0]
        flux,error,sn=fr.measure(shift)
        null=trial(fr,offsets+shift)
        scale=mad(null[np.isfinite(null)])
        fr.d['ra'],fr.d['dec']=unproject(fr.d[['east','north']].values,fr.pred).T
        try:
            stars=standards(*np.round(fr.pred,3))
            b,s,scatter,n,near=zp(fr,stars)
        except Exception as exc:
            print('calibration missing',r.id,repr(exc)[:100],flush=True)
            continue
        bg=pd.read_csv(DATA/(r.id+'.bg.csv'))
        bg=bg[bg.survey=='PS1'].fixed
        quiet=len(bg)==3 and abs(bg).max()<2.5
        rec=dict(exp=r.id,band=r.band,t=r.mjd,zp=b,slope=s,n=n,scatter=scatter,
                 modulus=r.modulus,phase=r.phase,flux=flux,error=max(scale,error),sn=sn,
                 local=scale/error,quiet=quiet,offset=norm(shift))
        result.append(rec)
        pd.DataFrame(result).to_csv(DATA/'colors.csv',index=False)
        print(r.band,n,'S/N',round(sn,2),'zero point',round(b,3),'slope',round(s,3),flush=True)
    return pd.DataFrame(result)

def profile(d,title,beta=.14):
    # At fixed colour, fit one amplitude by weighted linear least squares.
    colour=np.linspace(.15,1.35,1201)
    z=d.zp.values+d.slope.values*(colour[:,None]-.7)-d.modulus.values-beta*d.phase.values
    template=10**(.4*(z-5.))
    weight=d.error.values**-2
    amplitude=(template@(weight*d.flux.values))/((template**2)@weight)
    pred=template*amplitude[:,None]
    dev=((pred-d.flux.values)**2)@weight
    i=dev.argmin()
    hr=5.-2.5*np.log10(amplitude)
    hv=hr+.005+.462*colour+.013*colour**2
    par=(1329*10**(-hv/5)/400)**2
    ok=dev<=dev[i]+1.
    print(title,'n',len(d),'beta',beta,'chi2',round(dev[i],2),'dof',len(d)-2,
          'g-r, range',np.round([colour[i],colour[ok].min(),colour[ok].max()],3),
          'Hr',round(hr[i],3),'Hv',round(hv[i],3),'D at .12',round(400*np.sqrt(par[i]/.12),1),
          '400 km pV',round(par[i],4),flush=True)
    return colour[i],hv[i],par[i]

def report(d):
    print(d.round(4).to_string(index=False))
    for name,s in [('all DECam',d),('quiet DECam',d[d.quiet]),('g and i',d[d.band.isin(['g','i'])])]:
        profile(s,name)
    cfht=pd.read_csv(DATA/'photometry.csv')
    both=pd.concat([d,cfht],ignore_index=True)
    for beta in [0.,.14,.25]:
        _,hv,_=profile(both,'DECam and CFHT',beta)
        if beta==.14:
            for albedo in [.04,.05,.06,.08,.12,.17]:
                print('albedo',albedo,'diameter',round(1329*10**(-hv/5)/np.sqrt(albedo),1))
    profile(pd.concat([d[d.quiet],cfht],ignore_index=True),'quiet DECam and CFHT')
    # Correlated errors within a night and unknown rotation are important.
    night=np.floor(both.t-.5).astype(int)
    results=[profile(both[night!=k],'omit '+str(k)) for k in np.unique(night)]
    print('omission extrema',np.min(results,axis=0),np.max(results,axis=0))
    sensitivity(both,night)

def sensitivity(d,night):
    # Keep the covariance fixed across all trial models. A 0.10 or 0.20
    # mag common offset per night is a test assumption, not a measured spin.
    c=np.linspace(.15,1.35,1201)
    hv=np.linspace(4.9,6.3,1401)
    z=d.zp.values+d.slope.values*(c[:,None]-.7)-d.modulus.values-.14*d.phase.values
    template=10**(.4*(z-5.))
    vtor=.005+.462*c+.013*c*c
    amplitude=10**(-.4*(hv[None,:]-5.-vtor[:,None]))
    same=np.equal.outer(night.values,night.values)
    expected=10**(.4*(d.zp.values-d.modulus.values-.14*d.phase.values-5.30))
    y=d.flux.values
    for jitter in [0.,.1,.2]:
        scale=expected*jitter*np.log(10)/2.5
        cov=np.diag(d.error.values**2)+np.outer(scale,scale)*same
        prec=np.linalg.inv(cov)
        # Exact quadratic in amplitude for each trial colour.
        chi=(y@prec@y)-2*(template@prec@y)[:,None]*amplitude
        chi+=np.sum((template@prec)*template,axis=1)[:,None]*amplitude**2
        a,b=np.unravel_index(np.argmin(chi),chi.shape)
        allowed=hv[chi.min(axis=0)<=chi[a,b]+1.]
        print('night scatter',jitter,'chi2',round(chi[a,b],2),'colour',c[a],
              'Hv and profile',np.round([hv[b],allowed.min(),allowed.max()],3),
              '400 km pV range',np.round((1329*10**(-np.array([allowed.max(),allowed.min()])/5)/400)**2,4))

if __name__=='__main__':report(calibrate())
