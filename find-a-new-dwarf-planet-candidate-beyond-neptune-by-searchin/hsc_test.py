"""Verify the Subaru orbits and test their individual positions on independent maps."""
from hsc_static import *
from scipy.ndimage import map_coordinates
import hashlib,io,gzip
saved=Path('measurements')
def freeze():
    allfits=pd.read_csv(area/'sets.csv')
    d,w=get()
    ids=sorted(set(int(i) for v in allfits.ids for i in v.split()))
    a=positions(d.loc[ids],w)
    a.to_csv(saved/'hsc-triples-points.csv',index=False)
    allfits.to_csv(saved/'hsc-triples.csv',index=False)
    seeds=pd.read_csv(area/'proposals.csv.gz')
    seeds.to_csv(saved/'hsc-triples-seeds.csv',index=False)
    q,x=summary()
    out={}
    for r in x.itertuples():
        raw=(area/(r.name+'.fits')).read_bytes()
        out[r.name]=np.frombuffer(raw,np.uint8)
    np.savez_compressed(saved/'hsc-dr10.npz',**out)
def test_stamp(r,raw,controls):
    h=fits.getheader(io.BytesIO(raw))
    a=fits.getdata(io.BytesIO(raw)).astype(float)
    z=measure(h,a,r)
    w=WCS(h,naxis=2)
    x,y=w.all_world2pix([[r.ra,r.dec]],0)[0]
    yy,xx=np.indices(a.shape[-2:])
    rr=np.hypot(xx-x,yy-y)*.262
    scores=[]
    for t in a:
        q=gaussian_filter(t,1.85)
        noise=q[(rr>3)&(rr<16)]
        if mad(noise)>1.e-8:scores.append((q-np.median(noise))/mad(noise))
    u=np.sum(scores,axis=0)
    u=u/mad(u[(rr>3)&(rr<16)])
    # Match the nearest-pixel centering rule of the original test.
    ij=np.rint(controls/.262+np.array([x,y])).astype(int)
    val=u[ij[:,1],ij[:,0]]
    assert abs(z['center']-val[0])<1e-5
    print(r.name,'score',round(val[0],2),'offset',round(z['offset'],3),'brighter shifts',sum(val[1:]>=val[0]),'filters above three',sum(z.get(k,0)>3 for k in 'griz'))
    return val
def report(all_cases=False):
    a=pd.read_csv(saved/'hsc-triples.csv')
    b=pd.read_csv(saved/'hsc-triples-points.csv')
    s=pd.read_csv(saved/'hsc-triples-seeds.csv')
    print('three-night proposals',len(s),'sets',len(a),'by number of dates',a.nights.value_counts().to_dict())
    assert s[['i','j','k']].drop_duplicates().shape[0]==len(s)
    rng=np.random.default_rng(9011)
    th=rng.uniform(0,2*np.pi,4096)
    offset=np.r_[[[0.,0.]],np.sqrt(rng.uniform(2.5**2,14.**2,len(th)))[:,None]*np.c_[np.cos(th),np.sin(th)]]
    with np.load(saved/'hsc-dr10.npz',allow_pickle=False) as images:
        for _,r in a.iterrows():
            ids=list(map(int,r.ids.split()))
            assert set(s.loc[r.trial,['i','j','k']])<=set(ids)
            x=b[b.uid.isin(ids)].sort_values('mjd')
            assert x.mjd.astype(int).nunique()==r.nights and len(x)==r.n
            if not all_cases and r.H>=6.6 and r.nights<4:continue
            z=s.loc[r.trial]
            seed=x[x.uid.isin(z[['i','j','k']])]
            f=fit(seed,z.r)
            if len(seed)<len(x):f=fit(x,elements(f.state)['r'])
            assert abs(f.rms-r.rms)<.0001,(r.trial,len(x),f.rms,r.rms)
            e=elements(f.state)
            H=x.V.median()-10*np.log10(e['r'])
            assert abs(H-r.H)<.001
            if r.H>=6.6:continue
            print('case',int(r.trial),'n',len(x),'r',round(e['r'],2),'H',round(H,3),'RMS',round(f.rms,3))
            results=[]
            for k,y in x.groupby('name'):
                m=y.iloc[0].copy()
                m['ra']=y.ra.mean()
                m['dec']=y.dec.mean()
                from types import SimpleNamespace
                point=SimpleNamespace(name=k,ra=m.ra,dec=m.dec)
                results.append(test_stamp(point,images[k].tobytes(),offset))
            low=np.min(results,axis=0)
            print('all three',round(low[0],2),'control triples as strong',sum(low[1:]>=low[0]),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    x=p.parse_args()
    if x.freeze:freeze()
    report(x.all)
