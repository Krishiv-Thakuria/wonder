"""Return to individual ZTF alerts after selecting once per season between 34 and 55 au."""
import ztf_appulse as app
import ztf_multi as multi
from ztf_appulse import *
from proximity import state
from known import Catalog
from pathlib import Path
where=root/'year-inner'/'r34'
archive=saved/'ztf-inner'
def measure(d):
    ids=set(d.id)
    frames=[]
    for i,b in d.groupby('tile'):
        if not multi.cache(multi.sql(i)).exists():continue
        a=multi.alerts(i)
        x=a[a.oid.isin(b.id)].copy()
        ids-=set(x.oid)
        frames.append(x)
    print('groups',d.id.nunique(),'new',len(ids),flush=True)
    if ids:frames.append(photometry(sorted(ids)))
    t=pd.concat(frames,ignore_index=True).drop_duplicates(['oid','candid']).sort_values(['mjd','candid'])
    assert set(t.oid)==set(d.id)
    return t
def freeze():
    archive.mkdir(parents=True,exist_ok=True)
    app.home=where.parent
    s,a,d=app.sample(221,34)
    controls=pd.concat([pd.read_csv(f).assign(tile=int(f.parent.name)) for f in sorted(where.glob('*/orbits.csv'))],ignore_index=True)
    b=pd.concat([pd.read_csv(f).assign(tile=int(f.parent.name)) for f in sorted(where.glob('*/positions.csv'))],ignore_index=True)
    print(len(s),len(a),len(controls),len(b),flush=True)
    used=set(b.id)
    a['shared']=a.ids.map(lambda z:len(set(z.split())&used))
    q=a[a.shared<4]
    print('other groups',len(q),q.ids.nunique(),q.tile.value_counts().to_dict(),flush=True)
    t=measure(d[d.id.isin(set(' '.join(q.ids).split()))])
    # Recheck cases where the broker object count differs from the detection table.
    count=t.groupby('oid').size()
    b0=d.drop_duplicates('id').set_index('id').loc[count.index]
    ids=sorted(count.index[count!=b0.ndet])
    repeat=photometry(ids)
    repeat.to_csv(archive/'repeat.csv',index=False)
    c=Catalog()
    known=[]
    for label in sorted(controls.nearest.unique()):
        i=np.flatnonzero(c.name==label).item()
        known.append(dict(body=label,epoch=c.t[i],**dict(zip(cols,state(c,i)))))
    for key,f in dict(fields=s,solutions=controls,members=b,known=pd.DataFrame(known),groups=d,alerts=t,seeds=a).items():
        f=f.drop(columns=[k for k in ['V','H','dV'] if k in f])
        f.to_csv(archive/(key+'.csv'),index=False)
def check(all_controls=False):
    s,c,b,known,d,t,a=[pd.read_csv(archive/(k+'.csv')) for k in ['fields','solutions','members','known','groups','alerts','seeds']]
    print('fields',len(s),'stats',s.sum().to_dict(),flush=True)
    print('seeds',len(a),'outside controls',sum(a.shared<4),'unique lists',a.ids.nunique(),flush=True)
    assert len(a)==sum(s.fitted) and len(c)==sum(s.solutions)
    assert (a.ids.map(lambda item:len(set(item.split())&set(b.id)))==a.shared).all()
    print('control solutions',len(c),'distinct',c.nearest.nunique(),'distinct groups',b.id.nunique(),flush=True)
    known=known.set_index('body')
    result=[]
    for r in c.itertuples():
        x=b[(b.tile==r.tile)&b.id.isin(r.ids.split())].sort_values('mjd')
        y=known.loc[r.nearest]
        f=Fit(x.mjd,site,x.ra,x.dec,.18,epoch=y.epoch,limits=(58000.,61600.))
        err=AS*norm(f.evaluate(y[cols].to_numpy(float),f.t,f.obs)[0]-f.v)
        print(r.tile,r.nearest,len(x),'max',round(max(err),3),'rms',round(float(np.mean(err**2)**.5),3),flush=True)
        if all_controls:
            f=Fit(x.mjd,site,x.ra,x.dec,.18,epoch=r.epoch,limits=(58000.,61600.)).solve(np.array([getattr(r,k) for k in cols]))
            assert abs(f.rms-r.rms)<.001
            print('refit',f.rms,flush=True)
    repeat=pd.read_csv(archive/'repeat.csv')
    counts=t.groupby('oid').size()
    u=d.drop_duplicates('id').set_index('id').loc[counts.index]
    changed=counts.index[counts!=u.ndet]
    assert set(changed)==set(repeat.oid)
    assert set(zip(repeat.oid,repeat.candid))==set(zip(t.oid[t.oid.isin(changed)],t.candid[t.oid.isin(changed)]))
    print('returned memberships',len(t),'distinct',t.candid.nunique(),'discrepant groups',len(changed),flush=True)
    for j,r in a[a.shared<4].drop_duplicates('ids').iterrows():
        z=d[(d.tile==r.tile)&d.id.isin(r.ids.split())].sort_values('mjd')
        assert len(z)==4 and z.year.nunique()==4
        times=t[t.oid.isin(z.id)].copy().merge(z[['id','firstmjd','deltajd']],left_on='oid',right_on='id',validate='many_to_one')
        ok=(times.mjd>=times.firstmjd-.001)&(times.mjd<=times.firstmjd+times.deltajd+.001)
        y=times[ok].copy()
        assert y.oid.nunique()==4 and y.candid.is_unique
        z=z.copy()
        z['ndet']=z.id.map(y.groupby('oid').size())
        info=assess(z,y,r)
        info['discrepant']=sum(z.id.isin(changed))
        info['excluded']=sum(~ok)
        info['single']=sum(z.ndet==1)
        result.append(dict(trial=j,tile=r.tile,**info))
    u=pd.DataFrame(result)
    print('other sets',len(u),'consistent directions',sum(u.reverse==0),'minimum rms',min(u.rms),'minimum worst motion',min(u.motion),flush=True)
    print(u.nsmallest(10,'rms').round(4).to_string(index=False))
    return u
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--refit',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    q=check(a.refit)
    if a.freeze:q.to_csv(archive/'individual.csv',index=False)
    else:
        v=pd.read_csv(archive/'individual.csv')
        np.testing.assert_allclose(q[['rms','motion']],v[['rms','motion']],atol=.001)
