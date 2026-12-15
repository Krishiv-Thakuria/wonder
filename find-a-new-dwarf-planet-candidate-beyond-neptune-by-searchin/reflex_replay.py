"""Replay the first four NSC cones and the independent Legacy image test."""
from reflex_inject import *
from reflex_search import process,compiler
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
from sky import AS
def pack():
    p,a=tables()
    ex=all_visits()
    _,_,u=survey(130,look=False)
    a.iloc[[1,3]].to_csv(store/'reflex-groups.csv',index_label='group')
    p.loc[1:4].to_csv(store/'reflex-plan.csv',index_label='field')
    recent=[];previous=[];allstats=[];targets=[]
    for k in range(1,5):
        t=p.loc[k]
        x=a.loc[int(t.i)]
        b=u[u.oid==int(x['name'])].sort_values('utc')
        recent.append(b[['oid','measurement_id','mjd','utc','ra','dec','V','visit','band']].assign(field=k))
        d=frame(k,ex)
        d=d[(abs(d.V-x.mag)<1.17)&(d['flags']==0)&(d.fwhm/d.seeing).between(.59,1.60)]
        previous.append(d[['id','ra','dec','mjd','V','filter','expnum']].assign(field=k))
        w=dest/f'{k:02d}'
        s=json.loads((w/'stats.json').read_text())
        assert s['rows']==len(d)
        for col in ['counts','predictions','hits']:
            for j,z in enumerate(s.pop(col)):s[col+str(j)]=z
        allstats.append(s)
        targets.append(pd.read_csv(w/'fits.csv').assign(field=k))
    pd.concat(recent).to_csv(store/'reflex-rubin.csv',index=False)
    pd.concat(previous).to_csv(store/'reflex-nsc.csv.gz',index=False)
    pd.DataFrame(allstats).to_csv(store/'reflex-counts.csv',index=False)
    pd.concat(targets).to_csv(store/'reflex-fits.csv',index=False)
    for name in ['positions','seeds']:
        q=pd.concat([pd.read_csv(dest/f'{k:02d}'/(name+'.csv')).assign(field=k) for k in range(1,5)])
        q.to_csv(store/f'reflex-{name}.csv',index=False)
def run(full=False):
    p=pd.read_csv(store/'reflex-plan.csv').set_index('field')
    a=pd.read_csv(store/'reflex-groups.csv',dtype={'name':str}).set_index('group')
    d=pd.read_csv(store/'reflex-nsc.csv.gz',converters=dict(ra=float,dec=float,mjd=float,V=float))
    u=pd.read_csv(store/'reflex-rubin.csv',converters=dict(ra=float,dec=float,mjd=float,V=float))
    stats=pd.read_csv(store/'reflex-counts.csv').set_index('field')
    fit=pd.read_csv(store/'reflex-fits.csv')
    pts=pd.read_csv(store/'reflex-positions.csv')
    seed=pd.read_csv(store/'reflex-seeds.csv')
    print('totals',stats.sum().to_dict(),flush=True)
    assert stats.solutions.sum()==len(fit)
    print('solutions',len(fit),'minimum rms',fit.rms.min(),'max original nights',fit.epochs.max())
    assert (fit.epochs==3).all()
    if full:
        import reflex_search
        ROOT.mkdir(exist_ok=True,parents=True)
        with TemporaryDirectory(dir=ROOT) as tmp:
            reflex_search.dest=Path(tmp)
            lib=compiler()
            for k,r in p.iterrows():
                q=d[d.field==k].reset_index(drop=True)
                b=u[u.field==k]
                x=a.loc[int(r.i)]
                w=Path(tmp)/str(k)
                w.mkdir()
                with redirect_stdout(StringIO()):
                    z=process(k,w,x,b,q,(x.ra,x.dec),lib,tile=r)
                print('rerun',z,flush=True)
                assert z['hits']==stats.loc[k].filter(regex='^hits').to_list()
                assert z['solutions']==stats.loc[k].solutions
                results=pd.read_csv(w/'fits.csv').set_index('trial').sort_index()
                target=fit[fit.field==k].set_index('trial').sort_index()
                assert results.index.equals(target.index)
                np.testing.assert_allclose(results.rms,target.rms,atol=.00005)
    for key in [(1,68620,558552)]:
        k,j,num=key
        s=seed[(seed.field==k)&(seed.trial==j)].iloc[0]
        q=pts[(pts.field==k)&(pts.trial==j)]
        f=solve(q,s)
        e=elements(f.state)
        print('trial',key,'RMS',f.rms,e)
        frame=read(store/f'reflex-{k:02d}-{j}-{num}.npz')
        r=frame[0]
        t=r['mjd_obs']+r['exptime']/172800.
        assert np.min(abs(q.mjd-t))>5
        rd,c,_=f.predict(np.array([t]),'W84')
        sig=np.sqrt(np.linalg.eigvalsh(c)[0,-1])
        print('prediction',t,rd,sig,flush=True)
        v=q.V.median()
        result,z=calibrate(frame,rd[0],v-bands[r['filter']])
        assert abs(result['sn'])<1 and sum(z[:,1]>5)==80 and sum(z[:,2]>5)>=75
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:pack()
    run(a.all)
