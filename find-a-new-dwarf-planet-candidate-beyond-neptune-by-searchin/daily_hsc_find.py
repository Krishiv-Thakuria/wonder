"""Search all anonymous COSMOS groups in the new file, ignoring name order."""
from daily_hsc import *
from arc_nodes import Arc
from anchors import colors
from contextlib import redirect_stdout
from io import StringIO
def triples(a):
    a=a.assign(V=a.mag+a.band.map(colors).fillna(.20))
    b=a.groupby('name')[['mjd','ra','dec','V']].mean().sort_values('mjd').reset_index()
    u=Arc(b,'T09',(150.,2.))
    with redirect_stdout(StringIO()):v=list(u.triples(12,111,28.,430.,3.))
    print('groups',len(b),'trials',u.count[:4].tolist(),flush=True)
    tested=set()
    for i,j,k,g,h in v:
        for left,mid,right,r in zip(i,j,k,1/g):
            ids=tuple(b.name.iloc[[left,mid,right]])
            if any(set(ids)<=s for s in tested):continue
            p=a[a.name.isin(ids)]
            try:
                f=model(p,r)
                e=elements(f.state)
                if f.rms>.37 or not (e['a']>0 and e['q']>5.):continue
                rd,c,_=f.predict(a.mjd.to_numpy(),'T09')
                q=a.assign(miss=AS*norm(vec(*rd.T)-vec(a.ra,a.dec)))
                ok=q.groupby('name').miss.median()
                members=frozenset(ok[ok<2.].index)
                if len(members)<4 or members in tested:continue
                tested.add(members)
                d=a[a.name.isin(members)]
                z=model(d,e['r'],True)
                if z.rms>.35:continue
                print('seed',ids,'nights',len(members),'records',len(d),flush=True)
                yield members
            except (ValueError,RuntimeError,np.linalg.LinAlgError):continue
def run(freeze=False):
    src=dest/'fresh-cosmos.csv'
    if freeze:source().to_csv(src,index=False)
    a=pd.read_csv(src)
    found=list(triples(a))
    top=[k for k in found if not any(k<q for q in found)]
    print('maximal sets',len(top))
    result=[]
    for ids in top:
        d=a[a.name.isin(ids)].copy()
        d['V']=d.mag+d.band.map(colors).fillna(.2)
        f=model(d,free=True)
        e=elements(f.state)
        u,_,delta=f.evaluate(f.state,f.t,f.obs)
        h=np.median(d.V-5*np.log10(norm(f.obs+u*delta[:,None])*delta))
        print('label',min(ids),'dates',len(ids),'span',round(np.ptp(d.mjd),3),'positions',len(d),
              'RMS',round(f.rms,4),'r',round(e['r'],3),'H proxy',round(h,3),
              'diameter at .04',round(1329/.2*10**(-.2*h),2),flush=True)
        days=d.mjd.astype(int)
        for day in np.unique(days):
            train=d[days!=day]
            test=d[days==day]
            g=model(train,45.,True)
            pred,c,_=g.predict(test.mjd.to_numpy(),'T09')
            err=AS*norm(vec(*pred.T)-vec(test.ra,test.dec))
            result.append(dict(label=min(ids),held=test.name.iloc[0],n=len(test),day=day,mean=np.mean(err),
                               worst=max(err),major=np.max(np.sqrt(np.linalg.eigvalsh(c)[:,1]))))
        # Chronological split. No withheld point contributes to initialization.
        last=np.unique(days)[-max(1,len(ids)//4)]
        train=d[days<last]
        test=d[days>=last]
        g=model(train,45.,True)
        pred,c,_=g.predict(test.mjd.to_numpy(),'T09')
        err=AS*norm(vec(*pred.T)-vec(test.ra,test.dec))
        print('trained on first',len(train),'predicted',len(test),'worst',round(max(err),4),'median',round(np.median(err),4),flush=True)
    t=pd.DataFrame(result)
    print(t.round(4).to_string(index=False))
    if freeze:t.to_csv(dest/'fresh-cosmos-hold.csv',index=False)
    else:
        ref=pd.read_csv(dest/'fresh-cosmos-hold.csv')
        assert np.array_equal(t.held,ref.held)
        np.testing.assert_allclose(t.worst,ref.worst,atol=.002)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    run(p.parse_args().freeze)
