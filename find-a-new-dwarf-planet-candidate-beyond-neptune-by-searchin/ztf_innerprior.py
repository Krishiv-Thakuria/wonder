"""Identify known distant bodies among the four-season trials with no detected fifth group."""
from ztf_innercheck import *
def collect():
    d=pd.read_csv(archive/'groups.csv')
    a=pd.read_csv(archive/'seeds.csv')
    a=a[a.shared<4]
    d=d[d.id.isin(set(' '.join(a.ids).split()))].drop_duplicates('id')
    t=pd.read_csv(archive/'alerts.csv').merge(d[['id','mjd','deltajd']],left_on='oid',right_on='id',suffixes=('','_group'),validate='many_to_one')
    return a,d,t[abs(t.mjd-t.mjd_group)<=.5*t.deltajd+.001].copy()
def freeze_states(d):
    c=Catalog()
    names=set()
    matches=[]
    for r in d.itertuples():
        name,gap=c.near(r.mjd,site,r.ra,r.dec,1)[0]
        if gap<75:names.add(name)
        matches.append(dict(oid=r.id,nearest=name,separation=gap))
    pd.DataFrame(matches).to_csv(archive/'screen.csv',index=False)
    rows=[]
    for label in sorted(names):
        j=np.flatnonzero(c.name==label).item()
        rows.append(dict(body=label,epoch=c.t[j],**dict(zip(cols,state(c,j)))))
    pd.DataFrame(rows).to_csv(archive/'extra-states.csv',index=False)
def test(freeze):
    a,d,t=collect()
    if freeze:freeze_states(d)
    states=pd.read_csv(archive/'extra-states.csv')
    matches=[]
    for _,r in states.iterrows():
        f=Fit(t.mjd,site,t.ra,t.dec,.20,epoch=r.epoch,limits=(58000.,61600.))
        dist=AS*norm(f.evaluate(r[cols].to_numpy(float),f.t,f.obs)[0]-f.v)
        w=t.assign(body=r.body,sep=dist)
        peak=w.groupby('oid').sep.transform('max')
        if min(peak)<1.6:matches.append(w[peak<1.6])
    b=pd.concat(matches,ignore_index=True)
    print('matches',b.groupby('body').agg(groups=('oid','nunique'),detections=('candid','nunique'),worst=('sep','max')).round(3).to_string())
    tests=[]
    for j,r in a.iterrows():
        y=b[b.oid.isin(r.ids.split())]
        if not len(y):continue
        tests.append(dict(trial=j,groups=y.oid.nunique(),body=' / '.join(y.body.unique()),worst=y.sep.max()))
    q=pd.DataFrame(tests)
    print(q.head(15).round(4).to_string(index=False))
    print('full matches',len(q[q.groups==4]),'incomplete',len(q[q.groups<4]))
    if freeze:b[['body','oid','candid','sep']].to_csv(archive/'other-matches.csv',index=False)
    else:np.testing.assert_allclose(b.sep,pd.read_csv(archive/'other-matches.csv').sep,atol=.001)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    test(p.parse_args().freeze)
