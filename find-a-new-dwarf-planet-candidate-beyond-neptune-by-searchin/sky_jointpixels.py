"""Check fixed predictions of the seven-point mixed-survey fit in separate ZTF images."""
from sky_jointverify import *
from sky_driftfit import measure
from ztf_pixels import profile
from ztf_frames import meta
p=base/'3'
packet=Path('measurements/mixed-south')
def measurements(src):
    x=measure(pd.read_csv(src/'frames.csv')).assign(code='Q55')
    z=pd.read_csv(src/'alerts.csv')
    y=z[z.oid.isin(['ZTF23aalkgbf','ZTF23aalvzlo'])].copy().sort_values('mjd')
    y['V']=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55})
    d=pd.concat([x,y.assign(code='I41')],ignore_index=True)
    assert len(x)==2 and len(y)==5
    a=pd.read_csv(src/'fits.csv.gz')
    r=a[a.tile==3].iloc[0]
    f=Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,np.where(d.code==site,.23,.26),epoch=r.epoch,limits=(57770.,60150.))
    f.solve(r[statecols].to_numpy(float))
    d['miss']=norm(f.res)
    print('full rms',f.rms,'max',d.miss.max(),elements(f.state),flush=True)
    return f,d
def plan(f,a):
    a=a[(a.filtercode.isin(['zr','zg']))&(a.maglimit>20.)&(a.seeing<3.)&(a.imgtypecode=='o')].copy()
    a['mjd']=a.obsjd-2400000.5+a.exptime/172800.
    a=a[~a.mjd.astype(int).isin([60087,60089])].copy()
    rd,c,_=f.predict(a.mjd.to_numpy(),'I41')
    a['lon'],a['lat']=rd.T
    a['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    inside=np.ones(len(a),bool)
    u=vec(a.lon,a.lat)
    v=vec(a.ra,a.dec)
    corners=[vec(a[f'ra{i}'],a[f'dec{i}']) for i in range(1,5)]
    for x,y in zip(corners,corners[1:]+corners[:1]):
        z=unit(np.cross(x,y))
        inside&=(np.sum(z*u,axis=1)*np.sign(np.sum(z*v,axis=1))>70/AS)
    b=a[inside].copy()
    b['date']=b.mjd.astype(int)
    b['score']=b.maglimit-.15*b.seeing-.48*(b.filtercode=='zg')-.18*b.sigma
    return b.sort_values(['score','pid'],ascending=False).drop_duplicates('date')
def run():
    f,x=measurements(packet)
    a=meta(188.65,-3.20,60060,60115,1.4)
    q=plan(f,a)
    print(q[['mjd','filtercode','maglimit','sigma','lon','lat']].head(8).round(4).to_string(index=False),flush=True)
    out=[]
    offsets=np.mgrid[-20:21:2.,-20:21:2.].reshape(2,-1).T
    offsets=offsets[(norm(offsets)>6)&(norm(offsets)<21)]
    for r in q.head(8).itertuples():
        if stop():return
        fun,info=profile(r)
        b=fun(offsets)
        expected=info['expected']*10**(.4*(20.5-19.35+(.29 if r.filtercode=='zg' else 0.)))
        h=dict(**info,expect19=expected,higher=int(sum(b>=info['score'])),n=len(b))
        out.append(h)
        print(r.pid,r.mjd,r.filtercode,round(info['score'],2),round(expected,2),h['higher'],flush=True)
        pd.DataFrame(out).to_csv(p/'results.csv',index=False)
        time.sleep(22)
if __name__=='__main__':run()
