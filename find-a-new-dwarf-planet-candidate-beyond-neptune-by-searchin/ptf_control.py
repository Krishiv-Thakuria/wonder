"""Check the sensitivity of the PTF short arc to radial velocity and time coverage."""
from ptf_arc import *
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
saved=Path('measurements')

def export():
    f=[]
    c=[]
    for i in range(9):
        d=raw(i)
        a=clean(d)
        f.append(a.assign(tile=i))
        u=pd.read_csv(folder/f'count{i:03d}.csv')
        assert u.n.iloc[0]==len(a)
        c.append(u.assign(total=len(d)))
    q=pd.concat(f,ignore_index=True)
    print('independent IDs',q.sid.nunique(),'after filtering',len(q))
    q.to_csv(saved/'ptf-fields.csv',index=False)
    pd.concat(c,ignore_index=True).to_csv(saved/'ptf-results.csv',index=False)
    d=pd.read_csv(folder/'fit000.csv')
    d.to_csv(saved/'ptf-trajectory.csv',index=False)

def check():
    q=pd.read_csv(saved/'ptf-fields.csv')
    c=pd.read_csv(saved/'ptf-results.csv')
    x=pd.read_csv(saved/'ptf-trajectory.csv')
    print('totals',c.drop(columns='tile').sum().to_dict())
    assert not q.duplicated(['tile','sid']).any() and c.fit.sum()==1
    assert len(q.drop(columns='tile').drop_duplicates())==q.sid.nunique()
    assert x.sid.is_unique and set(x.sid)<=set(q.sid)
    cat=Catalog()
    v=coordinates('Eris',x.mjd.values)
    err=AS*norm(v-vec(x.ra,x.dec))
    print('Eris',len(x),'dates',x.nid.nunique(),'span',np.ptp(x.mjd),'max',max(err),'rms',np.mean(err**2)**.5)
    for sig in [None,.002,.0009,.0003]:
        a=Fit(x.mjd,site,x.ra,x.dec,.24,limits=(56230.,56281.))
        g=limited(a,a.initial(x.initial.iloc[0]),sig) if sig else a.solve(a.initial(x.initial.iloc[0]))
        e=elements(g.state)
        print('prior',sig,'rms',g.rms,'r',e['r'],'a',e['a'],'e',e['e'],'q',e['q'],flush=True)
    omitted=[]
    for day,y in x.groupby('nid'):
        train=x[x.nid!=day]
        g,e=solve(train,1./x.initial.iloc[0])
        p,cov,_=g.predict(y.mjd.values,site)
        gap=AS*norm(vec(y.ra,y.dec)-vec(*p.T))
        omitted.extend(gap)
    print('omitted nights',len(omitted),'rms',np.mean(np.square(omitted))**.5,'max',max(omitted))
    return q,c,x

def rerun(q,c,x):
    from tempfile import TemporaryDirectory
    import ptf_arc
    cat=Catalog()
    with TemporaryDirectory() as tmp:
        prev=ptf_arc.folder
        try:
            ptf_arc.folder=Path(tmp)
            for k,d in q.groupby('tile'):
                d.to_csv(Path(tmp)/f'f{k:03d}.csv',index=False)
                with redirect_stdout(StringIO()):trial(k,cat)
                ct=pd.read_csv(Path(tmp)/f'count{k:03d}.csv')
                assert np.array_equal(ct.to_numpy(),c.loc[c.tile==k,ct.columns].to_numpy())
            z=pd.read_csv(Path(tmp)/'fit000.csv')
            assert set(z.sid)==set(x.sid)
            print('replay passed',len(z),'positions')
        finally:ptf_arc.folder=prev
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:export()
    rerun(*check())
