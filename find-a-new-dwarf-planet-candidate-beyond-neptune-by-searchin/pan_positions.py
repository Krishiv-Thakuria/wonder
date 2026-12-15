"""Query exact Pan-STARRS DR2 single exposure measurements through MAST."""
import argparse,hashlib,time,requests
from pan_single import url,folder,write,pd,np,Fit,state,Catalog,AS,norm,vec,lonlat

cols=['objID','detectID','filterID','imageID','obsTime','ra','dec','raErr','decErr','psfFlux','psfFluxErr',
      'psfQfPerfect','psfChiSq','psfMajorFWHM','psfMinorFWHM','infoFlag','infoFlag2','infoFlag3','expTime']


def detections(ra,dec,radius,low=None,high=None,flux=8e-6):
    params=dict(ra=round(ra,7),dec=round(dec,7),radius=radius,pagesize=70000,
                columns='['+','.join(cols)+']')
    if low is not None:params['obsTime.gte']=low
    if high is not None:params['obsTime.lte']=high
    if flux:params['psfFlux.gte']=flux
    dest=folder/('obs-'+hashlib.sha256(str(params).encode()).hexdigest()[:18]+'.csv.gz')
    if not dest.exists():
        start=time.monotonic()
        with requests.get(url+'detection.csv',params=params,stream=True,timeout=(20,210)) as r:
            r.raise_for_status()
            a=bytearray()
            for part in r.iter_content(131072):
                a.extend(part)
                if len(a)>20_000_000:raise ValueError('dense field')
        if not a.lower().startswith(b'objid,') or not a.endswith(b'\n'):raise ValueError(a[:200])
        if a.count(b'\n')>=70001:raise ValueError('page overflow')
        print('retrieved',ra,dec,radius,a.count(b'\n')-1,'seconds',round(time.monotonic()-start,2),flush=True)
        write(dest,a)
    d=pd.read_csv(dest)
    if low is not None:assert min(d.obsTime,default=low)>=low
    if high is not None:assert max(d.obsTime,default=high)<=high
    if flux:assert min(d.psfFlux,default=flux)>=.999*flux
    return d


def test(name='Eris',ra=25.0229348,dec=-4.0673916,rad=.18,low=55836,high=55885):
    d=detections(ra,dec,rad,low,high)
    print('nights',d.obsTime.astype(int).nunique(),'photos',d.imageID.nunique(),'total',len(d))
    if not len(d):return
    print(d.head(1).to_string(index=False))
    cat=Catalog()
    j=next(k for k,v in enumerate(cat.name) if v.endswith(' '+name))
    t,ix=np.unique(d.obsTime,return_inverse=True)
    a=Fit(t,'F51',t*0,t*0,.17,epoch=cat.t[j])
    u,_,_=a.evaluate(state(cat,j),a.t,a.obs)
    sep=AS*norm(vec(d.ra,d.dec)-u[ix])
    print('exposures',len(t),'inside',sum(AS*norm(vec(ra,dec)-u)<3600*rad),'near',sum(sep<1.2),flush=True)
    print(d.assign(sep=sep).nsmallest(10,'sep')[['objID','detectID','filterID','imageID','obsTime','ra','dec','psfFlux','psfFluxErr','sep']].round(7).to_string(index=False),flush=True)


if __name__=='__main__':test()
