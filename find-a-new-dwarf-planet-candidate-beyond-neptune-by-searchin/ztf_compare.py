"""Test pairs of disjoint ZTF groups without using names or catalog orbits."""
import argparse,time,json
from pathlib import Path
import pandas as pd,numpy as np
from ztf_review import folder,data,fit,site,vec,AS,norm,Fit,elements
from ztf_extra import cols
from ztf_rumina import out,saved
from sky import basis


def prepare(start,stop):
    members=[];groups=[]
    for i in range(start,stop):
        w=folder(i)
        tests=json.loads((w/'checked.json').read_text())
        if not tests:continue
        q=pd.DataFrame(tests)
        a=data(w)
        for t in tests:
            # Archive only the initial orbit and telescope data.
            if 'epoch' not in t or t['nights']<4:continue
            g=dict(tile=i,group=t['group'],selection=t['selection'],ids=t['ids'],epoch=t['epoch'],rms=t['rms'])
            g.update({k:t[k] for k in cols})
            groups.append(g)
        members.append(a[['id','mjd','ra','dec','support','r0']].assign(tile=i))
    z=pd.DataFrame(groups).drop_duplicates('ids').reset_index(drop=True)
    a=pd.concat(members,ignore_index=True).drop_duplicates('id')
    a=a[a.id.isin(' '.join(z.ids).split())]
    return z,a


def evaluate(z,a):
    x=a.set_index('id')
    other=vec(a.ra,a.dec)
    ts,ix=np.unique(a.mjd,return_inverse=True)
    rows=[pd.Index(a.id).get_indexer(s.split()) for s in z.ids]
    assert all(min(g)>=0 for g in rows)
    first=np.array([min(a.mjd.values[g]) for g in rows])
    last=np.array([max(a.mjd.values[g]) for g in rows])
    scores=[]
    pairs=set()
    for i,r in z.iterrows():
        gap=np.maximum(first-last[i],first[i]-last)
        js=np.flatnonzero((gap>135)&(gap<1590))
        if not len(js):continue
        b=x.loc[r.ids.split()].sort_values('mjd')
        f=Fit(b.mjd.values,site,b.ra.values,b.dec.values,.2,epoch=r.epoch,limits=(min(ts)-1,max(ts)+1))
        f.solve(r[cols].to_numpy(dtype=float))
        rd,c,_=f.predict(ts,site)
        v=vec(*rd.T)
        err=norm(v[ix]-other)*AS
        delta=np.einsum('nij,nj->ni',basis(v)[ix,:2],other-v[ix])*AS
        metric=np.linalg.solve(c[ix]+np.eye(2)*.35**2,delta[:,:,None])[:,:,0]
        deviation=np.sqrt(np.maximum(0,np.sum(metric*delta,axis=1)))
        for j in js:
            if i<j:pairs.add((i,j))
            u=rows[j]
            if min(err[u])>3600:continue
            rec=dict(i=i,j=j,arc=gap[j],median=np.median(err[u]),z=np.median(deviation[u]))
            if rec['z']<8. and rec['median']<1200.:
                train=x.loc[list(r.ids.split())+list(z.ids[j].split())].sort_values('mjd')
                try:
                    trial=fit(train,f,(min(ts)-1,max(ts)+1))
                    rec.update(rms=trial.rms,maximum=max(norm(trial.res)),**elements(trial.state))
                except (ValueError,OverflowError,np.linalg.LinAlgError) as e:rec['error']=type(e).__name__
            scores.append(rec)
    s=pd.DataFrame(scores)
    print('positions',len(a),'starting groups',len(z),'time-eligible unordered pairs',len(pairs),flush=True)
    if not len(s) or 'rms' not in s:raise RuntimeError('no linked groups')
    m=s[(s.rms<.35)&(s.maximum<1.)&(s.a>0)&(s.q>8)].copy()
    print('directional integrations',s.rms.notna().sum(),'passing',len(m))
    print(s.nsmallest(6,'z').round(5).to_string(index=False),flush=True)
    m['key']=m.apply(lambda t:' '.join(sorted((z.ids[int(t.i)]+' '+z.ids[int(t.j)]).split())),axis=1)
    return m.drop_duplicates('key'),s


def run(live,start=6,stop=24):
    if live:
        z,x=prepare(start,stop)
        z.to_csv(out/'training.csv',index=False)
        x.to_csv(out/'members.csv',index=False)
    else:
        z=pd.read_csv(saved/'rumina-training.csv')
        x=pd.read_csv(saved/'rumina-members.csv')
    m,s=evaluate(z,x)
    if live:
        m.to_csv(out/'linked.csv',index=False)
        s.to_csv(out/'scores.csv',index=False)
    for k in m.key:
        print('linked',k,flush=True)
    if not live:
        d=pd.read_csv(saved/'rumina-positions.csv')
        assert set(' '.join(m.key).split())==set(d[d.seed].id)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--stop',type=int,default=24)
    a=p.parse_args()
    run(a.live,stop=a.stop)
