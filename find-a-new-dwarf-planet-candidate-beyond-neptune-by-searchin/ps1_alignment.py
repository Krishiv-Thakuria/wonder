"""Measure the location of the stacked response relative to prior predictions.

Neither the systematic offsets nor individual PS1 points enter the orbit.
"""
import numpy as np,pandas as pd,warnings
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astropy.time import Time
from scipy.ndimage import map_coordinates
from fink_decams import three_model,ROOT
from ps1_measure import filtered
from pixels import unproject,mad
from sky import norm

def maps(tag):
    p=next(ROOT.glob('cone*/'+tag+'-three.npz')).parent
    f=three_model(p,tag)
    folder=p/(tag+'-warps')
    # Use exactly the matched-filter images for which a fixed-position
    # measurement was valid. Keep the previous split and magnitude weights out.
    records=[]
    for i,k in enumerate(['images','remaining']):
        path=folder/('requested.csv' if not i else 'more-requests.csv')
        d=pd.read_csv(path)
        e=pd.read_csv(folder/(k+'.csv'))
        epochs=e[e.fixed.notna()].mjd.values
        for r in d.itertuples():
            if not (folder/r.shortname).exists():continue
            h=fits.getheader(folder/r.shortname)
            t=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800.
            cls=np.flatnonzero(abs(t-epochs)<1.e-7)
            if not len(cls):continue
            records.append((i,r,h,t))
    rd,cov,_=f.predict(np.array([t for _,_,_,t in records]),'F51')
    small=np.mgrid[-10:11,-10:11].reshape(2,-1).T*.10
    center=len(small)//2
    offsets=np.load(folder/'images.npz')['offsets']
    allxy=(small[None,:,:]+offsets[:,None,:]).reshape(-1,2)
    data=[]
    vv=[]
    for (i,r,h,t),coord,c in zip(records,rd,cov):
        sig=np.clip(h.get('CHIP.SEEING',5)/2.355,1.25,4.)
        field,good,noise=filtered(fits.getdata(folder/r.shortname),sig)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        p0,px,py=w.all_world2pix(unproject(np.array([[0.,0.],[1.,0.],[0.,1.]]),coord),0)
        pos=(allxy@np.array([px-p0,py-p0])+p0).T[::-1]
        z=map_coordinates(field,pos,order=1).reshape(len(offsets),len(small))
        valid=map_coordinates(good.astype(float),pos,order=1).reshape(z.shape)>.999
        # Reject a patch that crosses a mask anywhere on the grid. This keeps
        # the sample size fixed as the centroid is varied.
        z[~valid.all(axis=1)]=np.nan
        if not np.isfinite(z[0,center]):continue
        data.append(dict(split=i,day=int(t),year=Time(t,format='mjd').datetime.year,
                         mjd=t,sigma=np.linalg.eigvalsh(c)[1]**.5,band=r.filter))
        vv.append(np.clip(z,-4.,4.).astype('f4'))
    d=pd.DataFrame(data)
    vv=np.array(vv)
    result=[]
    for cohort in ['first','second','both',*np.unique(d.year)]:
        if cohort=='first':use=d.split==0
        elif cohort=='second':use=d.split==1
        elif cohort=='both':use=d.day>0
        else:use=d.year==cohort
        nights=np.unique(d.day[use])
        if not len(nights):continue
        def mean(x):
            cnt=np.isfinite(x).sum(axis=0)
            return np.divide(np.nansum(x,axis=0),cnt,out=np.full(cnt.shape,np.nan),where=cnt>0)
        night=np.stack([mean(vv[(d.day==day)&use]) for day in nights])
        s=mean(night)
        has=(np.isfinite(night[:,:,center]).sum(axis=0)>=len(nights)*.8)
        s=s[has]
        best=np.argmax(s[0])
        ctrl=s[1:].max(axis=1)
        rec=dict(part=cohort,n=len(nights),images=sum(use),east=small[best,0],north=small[best,1],
                 offset=norm(small[best]),sigma=np.median(d.sigma[use]),fixed=s[0,center],peak=s[0,best],
                 higher=sum(ctrl>=s[0,best]),controls=len(ctrl))
        result.append(rec)
    q=pd.DataFrame(result)
    print(tag,flush=True)
    print(q.round(3).to_string(index=False),flush=True)
    q.to_csv(folder/'centering.csv',index=False)
if __name__=='__main__':
    for tag in ['2025_MA352','2025_MG352']:maps(tag)
