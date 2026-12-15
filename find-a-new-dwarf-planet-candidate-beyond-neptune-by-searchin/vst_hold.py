"""Hold out visits 13 to 30 on each trajectory in the VST follow-up."""
from vst_archive_check import *
def stem(k):
    return Path('measurements')/f'vst-more-{k}'

def split(k):
    path,g=orbit(k)
    table=pd.read_csv(path/'ordered.csv').iloc[:30].copy()
    train=pd.read_csv(str(where(k))+'-plan.csv')
    assert len(table)==30 and (table.order==0).all()
    assert list(table.shortname.iloc[:12])==list(train.shortname)
    d,z,c,pick=load(k)
    plan=table.iloc[12:].copy()
    mask=d.shortname.isin(plan.shortname).values
    assert int((~mask).sum())==sum(train.valid) and mask.sum()
    plan['sha256']=[hashlib.sha256((path/n).read_bytes()).hexdigest() for n in plan.shortname]
    plan['valid']=plan.shortname.isin(d.shortname)
    plan.to_csv(str(stem(k))+'-plan.csv',index=False)
    d[mask].to_csv(stem(k).with_suffix('.csv'),index=False)
    np.savez_compressed(stem(k).with_suffix('.npz'),z=z[mask],planted=c[mask],pick=pick)

def test(k,images=False):
    plan=pd.read_csv(str(stem(k))+'-plan.csv')
    train=pd.read_csv(str(where(k))+'-plan.csv')
    assert len(plan)==18 and pd.concat([plan,train]).mjd.astype(int).is_unique
    assert not set(plan.sha256)&set(train.sha256)
    path,g=orbit(k)
    rd,cv,_=g.predict(plan.mjd.to_numpy(),'F51')
    assert np.max(AS*norm(vec(*rd.T)-vec(plan.pred_ra,plan.pred_dec)))<.003
    d=pd.read_csv(stem(k).with_suffix('.csv'))
    assert list(d.shortname)==list(plan[plan.valid].shortname)
    with np.load(stem(k).with_suffix('.npz'),allow_pickle=False) as f:
        z,c,pick=f['z'],f['planted'],f['pick']
    assert z.shape==(len(d),len(shifts),65)
    np.testing.assert_allclose(d.nominal,z[:,0,0],atol=.00002)
    if images:
        for r in plan.itertuples():
            cached=(path/r.shortname).exists()
            retrieve(r,size=196,folder=path)
            if not cached:time.sleep(9.)
        t,z2,c2,pick2=experiment(k,len(plan),plan=plan,save=False)
        assert list(t.shortname)==list(d.shortname)
        np.testing.assert_equal(pick2,pick)
        np.testing.assert_allclose(z,z2,atol=.002,rtol=.0001,equal_nan=True)
        np.testing.assert_allclose(c,c2,atol=.002,rtol=.0001,equal_nan=True)
    a,b=report(k,d,z,c,pick)
    return d,np.array([len(d),sum(b[:,0]>5),sum(np.isfinite(b[:,0])),sum(a[pick,0]>5),sum(np.isfinite(a[pick,0]))])
def pixels(freeze):
    path=Path('measurements/vst-more-decam.csv')
    if freeze:
        data=[]
        for k,exp in [(666,138062),(666,255039),(613,861463)]:
            a=pd.read_csv(base/f'field{cases[k]}/pixel-{exp}.csv')
            data.append(a.assign(key=k,expnum=exp))
        pd.concat(data,ignore_index=True).to_csv(path,index=False)
    for k,d in pd.read_csv(path).groupby('key'):
        _,g=orbit(k)
        xy,cv,_=g.predict(d.mjd.to_numpy(),'W84')
        gap=AS*norm(vec(*xy.T)-vec(d.pred_ra,d.pred_dec))
        print('DECam',k,'gap',gap.round(4),'sn',d.sn.round(3).tolist(),flush=True)
        np.testing.assert_allclose(d.sn,d.flux/d.flux_err,atol=.001)
        assert max(gap)<.025
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--images',action='store_true')
    args=p.parse_args()
    stats=np.zeros(5,dtype=int)
    rows=[]
    for k in [0,666,613,619,635]:
        if args.freeze:split(k)
        d,s=test(k,args.images)
        if k:
            rows.append(d)
            stats+=s
    t=pd.concat(rows,ignore_index=True)
    print('totals',stats,'unique files',t.filename.nunique(),flush=True)
    pixels(args.freeze)
