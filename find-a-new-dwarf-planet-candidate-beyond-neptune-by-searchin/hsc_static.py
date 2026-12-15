"""Search for fixed sources at the positions of bright Subaru hypotheses."""
from hsc_triplets import *
from vista_blind import available,data as stacks
from scipy.ndimage import gaussian_filter
from pixels import mad
from astropy.wcs import WCS
from astropy.io import fits
import requests
def summary():
    a=pd.read_csv(area/'sets.csv')
    a=a[a.H<6.6].copy()
    d,w=get()
    x=pd.concat([d.loc[list(map(int,r.ids.split()))].assign(trial=r.trial) for r in a.itertuples()],ignore_index=True)
    return a,x
def fixed():
    a,x=summary()
    q=available()
    q=q[q.target.str.startswith('201')]
    y=stacks(q)
    tree=cKDTree(vec(y.ra,y.dec))
    ds,j=tree.query(vec(x.ra,x.dec),k=4)
    t=y.iloc[j[:,0]].reset_index(drop=True)
    p=x[['name','mjd','ra','dec','trial','V','S']].copy()
    p['sep']=ds[:,0]*AS
    p['matches']=(ds*AS<.6).sum(axis=1)
    p['sn']=t.sn
    p['row']=t.row
    print(p.round(4).to_string(index=False))
    return x
def retrieve(r):
    path=area/(r.name+'.fits')
    if not path.exists():
        if (ROOT/'halt').exists() or (area/'stop').exists():raise RuntimeError('paused')
        url='https://www.legacysurvey.org/viewer/fits-cutout'
        args=dict(ra=round(r.ra,7),dec=round(r.dec,7),layer='ls-dr10',bands='griz',pixscale=.262,size=148)
        res=requests.get(url,params=args,timeout=(20,140))
        res.raise_for_status()
        if not res.content.startswith(b'SIMPLE') or len(res.content)>3e6:raise ValueError(res.content[:80])
        path.write_bytes(res.content)
    return fits.getheader(path),fits.getdata(path).astype(float)
def measure(header,a,r):
    w=WCS(header,naxis=2)
    cx,cy=w.all_world2pix([[r.ra,r.dec]],0)[0]
    y,x=np.indices(a.shape[-2:])
    radius=np.hypot(y-cy,x-cx)*.262
    scores={}
    sums=[]
    for band,t in zip(header['BANDS'],a):
        v=gaussian_filter(t,1.85)
        region=(radius>3)&(radius<16)
        scale=mad(v[region])
        if not np.isfinite(scale) or scale<=1e-8:continue
        z=(v-np.median(v[region]))/scale
        scores[band]=z[round(cy),round(cx)]
        sums.append(z)
    combined=np.nansum(sums,axis=0)
    u=combined/mad(combined[region])
    j,i=np.unravel_index(np.argmax(np.where(radius<.79,u,-np.inf)),u.shape)
    return dict(name=r.name,center=u[round(cy),round(cx)],peak=u[j,i],offset=radius[j,i],**scores)
def run():
    _,x=summary()
    err=0
    for r in x.sort_values('V').itertuples():
        try:
            exists=(area/(r.name+'.fits')).exists()
            h,a=retrieve(r)
            z=measure(h,a,r)
            print(r.name,{k:round(float(v),2) for k,v in z.items() if k!='name'},flush=True)
            if not exists:time.sleep(26)
            err=0
        except (ValueError,requests.RequestException) as e:
            err+=1
            print('issue',type(e).__name__,str(e)[:92],flush=True)
            if err>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(54)
if __name__=='__main__':run()
