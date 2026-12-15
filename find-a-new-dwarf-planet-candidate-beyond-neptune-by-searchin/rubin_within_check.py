"""Predict the remainder of each returned arc from its earliest date and MPC."""
from rubin_within_prior import *
def test(b,d,z,style='night'):
    assert not d.mpc.any()
    first=d.utc.min()
    mask=d.utc.astype(int)==int(first) if style=='night' else d.utc==first
    t=pd.concat([b,d[mask].assign(code='X05',mjd=d[mask].utc)],ignore_index=True)
    pred=d[~mask].copy()
    assert len(pred)
    def model(q,state):
        g=Fit(q.mjd,q.code,q.ra,q.dec,.16,epoch=z.epoch,limits=(b.mjd.min(),d.utc.max()))
        return g.solve(state)
    old=model(b,z[cols].to_numpy(float))
    f=model(t,old.state)
    rd,c,_=f.predict(pred.utc.to_numpy(),'X05')
    pred['miss']=AS*norm(vec(*rd.T)-vec(pred.ra,pred.dec))
    pred['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    print('forecast',z['name'],style,'training',len(t),'held',len(pred),'arc',round(np.ptp(d.utc),3),
        'max',round(pred.miss.max(),4),'sigma',round(pred.sigma.max(),3),'rms',round(f.rms,4),flush=True)
    return pred
def subset(key):
    def load(kind):return pd.read_csv(out/'prior'/f'{key}-{kind}.csv')
    return load('old'),load('detections'),load('initial').iloc[0]
def freeze(keys):
    for kind in ('old','detections','initial'):
        data=pd.concat([pd.read_csv(out/'prior'/f'{key}-{kind}.csv') for key in keys],ignore_index=True)
        data.to_csv(here/f'within-{kind}.csv',index=False)
def check(make=False):
    def load(kind):return pd.read_csv(here/f'within-{kind}.csv')
    old,d,st=map(load,('old','detections','initial'))
    assert d.measurement_id.is_unique
    res=[]
    tests=[]
    for _,z in st.iterrows():
        b=old[old.key==z.key]
        a=d[d.key==z.key]
        result,u=fit(b,a,z)
        for k in ('priorFit','joint','discovery'):
            np.testing.assert_allclose(u[k].values,a[k].values,atol=.003)
        res.append(result)
        if not a.prior.any():
            for mode in ('night','one'):
                p=test(b,u,z,mode)
                tests.append(p[['key','utc','measurement_id','miss','sigma']].assign(method=mode))
    r=pd.DataFrame(res)
    print(r[['name','old','n','extra','newnight','rms','oldmax','hold','initial','span']].round(3).to_string(index=False))
    for k,t in r.groupby(r.prior==0):
        print('no prior alert',k,len(t),t[['old','n','prior','mpc','extra','newnight']].sum().to_dict(),'max residual',t.worst.max(),'worst forecast',t.hold.max(),flush=True)
    if make:
        r.to_csv(here/'within-report.csv',index=False)
        pd.concat(tests,ignore_index=True).to_csv(here/'within-first.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--keys',nargs='+')
    p.add_argument('--try-one')
    a=p.parse_args()
    if a.try_one:
        for mode in ['night','one']:test(*subset(a.try_one),style=mode)
    else:
        if a.keys:freeze(a.keys)
        check(bool(a.keys))
