"""Predict completely separate DECam images from the three-season solutions."""
import time,json,requests
import numpy as np,pandas as pd
from astropy.time import Time
from sky import DATA,AS,vec,norm
from orbit import Fit
from legacy import request,frames,score
from fink_archive import ROOT

def three_model(p,tag):
    s=np.load(p/(tag+'-three.npz'))
    f=Fit([60860.],'500',[0.],[0.],.20,epoch=float(s['epoch']),limits=(54000,62200))
    f.state,f.cov=s['state'],s['cov']
    return f

def available(p,tag,f):
    dest=p/(tag+'-catalog.json')
    if tag=='2025_MZ351':dest=DATA/'decam.json'
    if not dest.exists():
        xy=f.predict(np.arange(58200.,59500.,12.),'W84')[0]
        url='https://astroarchive.noirlab.edu/api/adv_search/find/'
        x,y=xy.T
        fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument']
        query=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],
               ['ra_center',float(x.min()-1.3),float(x.max()+1.3)],
               ['dec_center',float(y.min()-1.3),float(y.max()+1.3)],['exposure',30,1800]]
        r=requests.post(url,params={'limit':15000},json={'outfields':fields,'search':query},timeout=180)
        r.raise_for_status()
        if not isinstance(r.json(),list):raise ValueError('no catalog')
        dest.write_bytes(r.content)
        time.sleep(10)
    d=pd.DataFrame(json.loads(dest.read_text())[1:])
    d['mjd']=Time(d.dateobs_center.str.rstrip('Z').tolist(),format='isot').mjd
    d['id']=d.archive_filename.str.split('/').str[-1]
    d['band']=d.ifilter.str.split(' ').str[0]
    d=d.drop_duplicates('mjd').copy()
    pos,cov,_=f.predict(d.mjd.values,'W84')
    d['pred_ra'],d['pred_dec']=pos.T
    d['sigmax']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d['dist']=norm(vec(d.ra_center.values,d.dec_center.values)-vec(*pos.T))*AS/3600
    # Keep dates outside the season of the identified historical tracklet.
    prior={'2025_MA352':57958.,'2025_MG352':57270.,'2025_MZ351':60081.}[tag]
    t=d[(d.dist<1.07)&(abs(d.mjd-prior)>140)&(d.mjd<60676)&d.band.isin(['g','r','i','z'])].copy()
    t=t.sort_values(['sigmax','dist']).reset_index(drop=True)
    print(tag,len(d),'fields',len(t),'in radius',flush=True)
    t.to_csv(p/(tag+'-fields.csv'),index=False)
    return t

def inspect(tag,p,t):
    out=[]
    t=t[(t.mjd<59800)&(t.exposure>=50)].copy()
    t['priority']=t.band.map(dict(i=0,r=0,z=1,g=2))
    t=t.sort_values(['priority','dist','sigmax'])
    t['repeat']=t.groupby(t.mjd.astype(int)).cumcount()
    t=t.sort_values(['repeat','priority','dist','sigmax'])
    for r in t.head(16).itertuples():
        label=tag+'-'+r.id.split('_ooi')[0]
        try:
            bundle=request(label,r.pred_ra,r.pred_dec,size=156)
            for frame in frames(bundle):
                meas=score(frame,[r.pred_ra,r.pred_dec])
                if not meas:continue
                test=abs(meas['mjd']-r.mjd)<.0002
                out.append(dict(tag=label,target=test,pred_ra=r.pred_ra,pred_dec=r.pred_dec,
                                sigma=r.sigmax,**meas))
                if test:print(label,'signal',round(meas['sn'],3),'sigma',round(r.sigmax,3),'magnitude',round(meas['mag'],2),'controls',meas['exceed'],meas['n'],flush=True)
            if out:pd.DataFrame(out).to_csv(p/(tag+'-forced.csv'),index=False)
        except Exception as e:
            print('unavailable',label,type(e).__name__,flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [429,403]:break
            time.sleep(10)

if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument('--images',action='store_true')
    arg=cli.parse_args()
    if not (DATA/'decam.json').exists():
        from footprints import decam
        decam()
    for tag in ('2025_MA352','2025_MG352','2025_MZ351'):
        p=next(ROOT.glob('cone*/'+tag+'-three.npz')).parent
        try:
            t=available(p,tag,three_model(p,tag))
            if arg.images:inspect(tag,p,t)
        except Exception as e:print('missing',tag,repr(e)[:120],flush=True)
