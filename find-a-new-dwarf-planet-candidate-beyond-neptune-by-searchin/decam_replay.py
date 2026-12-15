"""Reproduce all 152 fourth-visit tests from archived astrometry."""
from decam_gravity import *
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
store=Path('measurements')
def file(key):
    return store/('motion-'+key+'.csv')
def save(key,d):
    d.to_csv(file(key),index=False)
def read(key):
    return pd.read_csv(file(key),dtype={'code':str,'source':str,'name':str})
def freeze():
    z=hits()
    save('hits',z)
    rows=[]
    for f in sorted(out.glob('*-four.json')):
        r=json.loads(f.read_text())
        for k in ['counts','hits']:
            for j,u in enumerate(r.pop(k)):r[k+str(j)]=u
        rows.append(r)
    save('tests',pd.DataFrame(rows))
    save('sky',pd.read_csv(out/'fields.csv'))
    a=pd.read_csv(out/'seeds.csv.gz')
    a[['ids','codes']].to_csv(store/'motion-associations.csv.gz',index_label='trial')
    y=pd.concat([pd.read_csv(f) for f in sorted(out.glob('eval-*.csv'))],ignore_index=True)
    save('fits',y)
    s=a.loc[sorted(set(y.trial)|{57845})].copy()
    s['trial']=s.index
    save('seeds',s)
    ids=set(map(int,' '.join(s.ids).split()))
    d=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str,'name':str})
    save('observations',d[d.uid.isin(ids)])
    rows=[]
    for f in sorted(dm.area.glob('*.json')):
        r=json.loads(f.read_text())
        rows.append([r['field']]+r['counts'])
    save('pairs',pd.DataFrame(rows,columns='field n timed possible kept resolved opposition'.split()))
def freeze_jpl(which):
    tables=[pd.read_csv(out/'prior'/f'{uid}-jpl.csv',dtype={'code':str,'source':str}) for uid in which]
    save('bodies',pd.concat(tables,ignore_index=True))
def replay(full):
    seeds,raw,z,y,p,t,a,b=map(read,['seeds','observations','hits','fits','pairs','tests','sky','bodies'])
    s=seeds.set_index('trial')
    print('fields',len(p),'raw',p.n.sum(),'selected pairs',p.kept.sum())
    print('triple search',a.third.sum(),a.involving.sum(),a.refined.sum())
    print('fields with predictions',len(t),'rows',t.n.sum(),'projections',t.counts0.sum(),'in field',t.counts1.sum())
    print('unique hits',z.groupby('control').size().to_list(),'trials',z[z.control==0].trial.nunique())
    print('strong',z[(z.sep<.55)&(z.dv<.85)].groupby('control').size().to_list())
    assert len(y)==152 and set(y.trial)==set(z[z.control==0].trial)
    q=y[y.p>.01]
    print('p>.01',len(q),'worst omission range',q.worst.min(),q.worst.max())
    print('most consistent',y.nsmallest(4,'worst')[['trial','p','H','miss','worst']].round(4))
    g=Gravity(49000.,61800.)
    selected=y if full else y[(y.p>.01)|(y.worst<3.)]
    for r in selected.itertuples():
        trial,d,v=targets(r.trial,s,raw,z)
        w=v[v.id.isin(r.confirm.split())]
        assert len(w)==len(r.confirm.split()) and np.min(abs(d.mjd.to_numpy()[:,None]-w.mjd.to_numpy()))>.45
        with redirect_stdout(StringIO()):
            m=fitcase(trial,d,w,g)
        assert abs(r.rms-m['rms'])<.0005 and abs(r.miss-m['miss'])<.003
        assert abs(r.H-m['H'])<.002
        if np.isfinite(r.worst):np.testing.assert_allclose(m['worst'],r.worst,rtol=.002,atol=.04)
    print('reproduced',len(selected),flush=True)
    allsets=pd.read_csv(store/'motion-associations.csv.gz')
    assert len(allsets)==a.refined.sum()
    assert np.all(allsets.loc[s.index,'ids']==s.ids)
    hit_indices=set()
    for name,u in b.groupby('body'):
        delta=norm(vec(u.ra,u.dec)-vec(u.jplra,u.jpldec))*AS
        np.testing.assert_allclose(u.miss,delta,atol=1.e-5)
        ids=set(map(str,u.uid))
        affected=allsets.ids.map(lambda z:bool(ids.intersection(z.split())))
        print(name,'unique',u.source.nunique(),'max',max(delta),'triples',sum(affected),'paths',y.trial.isin(allsets.index[affected]).sum())
        hit_indices.update(allsets.index[affected])
    print('total affected',len(hit_indices),y.trial.isin(hit_indices).sum())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--bodies',nargs='+',type=int)
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    if a.bodies:freeze_jpl(a.bodies)
    replay(a.all)
