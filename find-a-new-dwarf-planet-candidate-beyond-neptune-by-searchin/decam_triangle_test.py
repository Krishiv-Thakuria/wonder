"""Check all the extra-night combinations and identify contradictory rapid motion."""
from decam_triangle import *
from reflex_trails import motion
from pathlib import Path
saved=Path('measurements')/'galactic2013'
archive=Path('measurements')/'short2015'
def freeze():
    archive.mkdir(exist_ok=True)
    arr=[]
    counts=[]
    for file in sorted(place.glob('[0-9]*.csv.gz')):
        x=pd.read_csv(file)
        j=int(file.name.split('.')[0])
        counts.append(dict(seed=j,n=len(x),nights=x.mjd.astype(int).nunique()))
        if len(x):arr.append(x.assign(seed=j))
    pd.concat(arr,ignore_index=True).to_csv(archive/'narrow.csv',index=False)
    pd.DataFrame(counts).to_csv(archive/'counts.csv',index=False)
    q=pd.read_csv(place/'links.csv')
    q.to_csv(archive/'links.csv',index=False)
    ex=all_visits()
    m=pd.read_csv(saved/'motion.csv')
    out=[]
    for k in q.loc[q.nights==3,'seed'].unique():
        x=m.loc[k]
        d=pool(x,ex,list(pointings()))
        ids=q[q.seed==k]
        v=d[d.id.isin(set(ids['first'])|set(ids['second']))]
        hit=set()
        for row in v.itertuples():
            z=d[(abs(d.mjd-row.mjd)<.48)&(AS*norm(vec(d.ra,d.dec)-vec(row.ra,row.dec))<580)]
            hit.update(z.id)
        out.append(d[d.id.isin(hit)].assign(seed=k))
    pd.concat(out,ignore_index=True).to_csv(archive/'vicinity.csv',index=False)
def load_all():
    m=pd.read_csv(saved/'motion.csv')
    b=pd.read_csv(saved/'data.csv').set_index('id',drop=False)
    return m,b,*[pd.read_csv(archive/(k+'.csv')) for k in ['counts','narrow','links','vicinity']]
def fit(x,r):
    return Fit(x.mjd,'W84',x.ra,x.dec,.155,epoch=r.epoch,limits=(56300,60100)).solve(r[cols].to_numpy(float))
def test():
    m,b,c,d,a,p=load_all()
    print('fields',len(c),'n',c.n.sum(),'nonzero',sum(c.n>0),'two nights',sum(c.nights>1))
    trial=[]
    for u in c.itertuples():
        if u.n<2:continue
        q=d[d.seed==u.seed].reset_index(drop=True)
        x=m.loc[u.seed]
        trial.extend(solve(x,q,b.loc[x.ids.split()].sort_values('mjd')))
    v=pd.DataFrame(trial)
    print('replayed',len(v),'three',sum(v.nights==3),'seed count',v[v.nights==3].seed.nunique(),flush=True)
    assert set(zip(v.seed,v['first'],v.second))==set(zip(a.seed,a['first'],a.second))
    for k,g in a[a.nights==3].groupby('seed'):
        q=p[p.seed==k]
        w=b.loc[m.loc[k].ids.split()]
        for i,r in g.iterrows():
            h=q[q.id.isin([r['first'],r.second])]
            z=pd.concat([w,h],ignore_index=True)
            f=fit(z,r)
            e=elements(f.state)
            tracks=[max([u['n'] for u in motion(q,row)]+[0]) for row in h.itertuples()]
            print(k,i,'rms r q e H',np.round([f.rms,e['r'],e['q'],e['e'],z.V.median()-10*np.log10(e['r'])],4),'rapid',tracks,flush=True)
            if k==259:
                y=q[q.id.isin(set(g['first'])-set(h.id))]
                xy,cv,_=f.predict(y.mjd.to_numpy(),'W84')
                print('omission',y.id.values,norm(vec(*xy.T)-vec(y.ra,y.dec))*AS,flush=True)
    k=259
    g=a[(a.seed==k)&(a.nights==3)]
    q=p[(p.seed==k)&p.id.isin(set(g['first'])|set(g.second))]
    x=pd.concat([b.loc[m.loc[k].ids.split()],q],ignore_index=True).sort_values('mjd')
    f=fit(x,g.iloc[0])
    f.report()
    print('length',np.ptp(x.mjd),'median V',x.V.median(),flush=True)
    print('MPC',Catalog().near(x.mjd.iat[0],'W84',x.ra.iat[0],x.dec.iat[0]))
    return x,f
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    test()
