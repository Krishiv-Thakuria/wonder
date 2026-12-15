"""Test background sources and competing associations for the R195 bright paths."""
from parallax_replay import load_table,saved,cols,Fit,elements,AS,vec,norm
from parallax_common import area,folder,ROOT,measure,requests
from stripe_check import mast
from hsc_triplets import fit
from pixels import mad
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
import pandas as pd,numpy as np
import argparse,io,time
def north(fetch=False):
    a=load_table('groups')
    a=a[a.uid.isin([32129,32303,34298,36157])].copy()
    a['id']='old-'+a.name
    stack=[]
    for u in a.itertuples():
        if (ROOT/'halt').exists():return
        b=mast(u,folder) if fetch else pd.read_csv(folder/(u.id+'-stack.csv'))
        print('PS1',u.name,len(b),flush=True)
        stack.append(b.assign(uid=u.uid))
        if fetch:time.sleep(21)
    q=pd.concat(stack,ignore_index=True)
    q.to_csv(saved/'parallax-north.csv',index=False)
def freeze():
    b=pd.read_csv(folder/'static.csv')
    np.savez_compressed(saved/'parallax-light.npz',**{
        str(r.uid):np.frombuffer((area/(r.name+'.fits')).read_bytes(),np.uint8) for r in b.itertuples()})
    b.to_csv(saved/'parallax-light.csv',index=False)
    north()
def scores(r,raw,off):
    h=fits.getheader(io.BytesIO(raw))
    a=fits.getdata(io.BytesIO(raw)).astype(float)
    ref=measure(h,a,r)
    x,y=WCS(h,naxis=2).all_world2pix([[r.ra,r.dec]],0)[0]
    yy,xx=np.indices(a.shape[-2:])
    rr=np.hypot(xx-x,yy-y)*.262
    region=(rr>3)&(rr<16)
    ix,iy=np.rint(off/.262+[x,y]).astype(int).T
    z=[]
    for band,t in zip(h['BANDS'],a):
        q=gaussian_filter(t,1.85)
        scale=mad(q[region])
        if not np.isfinite(scale) or scale<=1.e-8:continue
        z.append((q-np.median(q[region]))/scale)
    v=np.nansum(z,axis=0)
    s=v[iy,ix]/mad(v[region])
    n=np.sum(np.asarray(z)[:,iy,ix]>=3,axis=0)
    assert abs(s[0]-ref['center'])<1e-6
    return s,n
def images():
    a,b,t=map(load_table,['fits','groups','tests'])
    a=a[(a.H<5.5)&(a.e<1)&(a.p>.01)&~a.trial.isin(t[t.same&(t.z>8)].trial)]
    light=pd.read_csv(saved/'parallax-light.csv')
    assert len(a)==34 and light.uid.is_unique
    rng=np.random.default_rng(36598)
    n=4096
    marks=np.zeros((len(a),n+1),bool)
    with np.load(saved/'parallax-light.npz',allow_pickle=False) as z:
        for v in light.itertuples():
            r=next(b[b.uid==v.uid].itertuples())
            ang=rng.uniform(0,2*np.pi,n)
            off=np.r_[[[0.,0.]],np.sqrt(rng.uniform(4**2,14**2,n))[:,None]*np.c_[np.cos(ang),np.sin(ang)]]
            s,k=scores(r,z[str(v.uid)].tobytes(),off)
            yes=(s>=6)&(k>=2)
            assert v.bands==k[0] and v.flag==yes[0] and abs(v.center-s[0])<1.e-6
            contains=a.ids.map(lambda p:str(v.uid) in p.split()).to_numpy()
            assert set(map(int,v.trials.split()))==set(a.trial[contains&~marks[:,0]])
            marks[contains]|=yes
            print(v.name,round(s[0],3),k[0],int(yes[1:].sum()),flush=True)
    print('flagged regions',light.flag.sum(),'of',len(light),'median',light[light.flag].center.median())
    print('trials',marks[:,0].sum(),'of',len(a),'shifted mean, p95 and max',np.mean(marks[:,1:].sum(axis=0)),np.quantile(marks[:,1:].sum(axis=0),[.95,1]))
    left=a[~marks[:,0]].trial.tolist()
    print('remaining',left)
    assert left==[118,119,503,508,517]
    q=pd.read_csv(saved/'parallax-north.csv').merge(b[['uid','name','ra','dec']],on='uid')
    if len(q):
        q['gap']=norm(vec(q.ra,q.dec)-vec(q.raStack,q.decStack))*AS
        print(q.sort_values('gap').groupby('uid').head(2)[['name','gap','rPSFMag','iPSFMag','primaryDetection']].round(4))
def competing():
    a,b=map(load_table,['fits','observations'])
    ids=[30651,30654,30655]
    h=b[b.uid.isin(ids)].sort_values('mjd')
    q=b[b.uid.isin(ids+[23028,656])].sort_values('mjd')
    f=fit(h,50.)
    r=elements(f.state)['r']
    print('2015 only',len(h),np.ptp(h.mjd),f.rms,r,h.V.median()-10*np.log10(r))
    assert len(h)==13 and f.rms<.212 and abs(r-49.793)<.01
    for _,v in a[a.trial.isin([503,508,517])].iterrows():
        used=list(map(int,v.ids.split()))
        y=q[q.uid.isin(used)]
        g=Fit(y.mjd,'T09',y.ra,y.dec,.165,epoch=v.epoch).solve(v[cols].to_numpy(float))
        test=h[~h.uid.isin(used)]
        rd,c,_=g.predict(test.mjd,'T09')
        gap=AS*norm(vec(*rd.T)-vec(test.ra,test.dec))
        full=Fit(q.mjd,'T09',q.ra,q.dec,.165,epoch=v.epoch).solve(g.state)
        print('trial',v.trial,'left out',len(test),'range',gap.min(),gap.max(),'joint RMS',full.rms)
        assert abs(g.rms-v.rms)<.0005 and min(gap)>21 and full.rms>21
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--north',action='store_true')
    x=p.parse_args()
    if x.north:north(True)
    if x.freeze:freeze()
    images()
    competing()
