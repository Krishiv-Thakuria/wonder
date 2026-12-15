"""Field-by-field edge pair results with individual orbits and image controls."""
from pathlib import Path
import json,argparse
from south_audit import passing,cols,dest,np,pd,vec,norm,AS
from south_chunks import folder
from dense_validation import holdout
from sky import basis

saved=Path('measurements')


def name(key):
    return saved/('south-full-'+key+'.csv')


def snapshot():
    data={k:[] for k in ['counts','trials','positions','fast','matches','support','independent','stack','requested','images']}
    for p in sorted(dest.glob('???/stats.json'))+sorted(folder.glob('*/stats.json')):
        w=p.parent
        s=json.loads(p.read_text())
        i=s['tile']
        k=str(i)+'-'+str(s.get('start',-1))
        s.update({'hits'+str(j):v for j,v in enumerate(s.pop('hits'))})
        a=pd.read_csv(w/'trials.csv') if s['trials'] else pd.DataFrame(columns=['ids'])
        assert len(a)==s['trials']
        data['counts'].append(pd.DataFrame([s]))
        for j,r,d in passing(i,w):
            key=k+'-'+str(j)
            data['trials'].append(pd.DataFrame([r]).assign(case=key,tile=i))
            data['positions'].append(d.assign(case=key))
            if i!=56:continue
            c=w/f'fit{j}'
            for key0 in ['fast','matches','support']:
                if (c/(key0+'.csv')).exists():
                    data[key0].append(pd.read_csv(c/(key0+'.csv')).assign(case=key))
            u=pd.read_csv(c/'nearest.csv')
            data['independent'].append(u.assign(case=key))
            if (c/'matches.csv').exists() or (c/'fast.csv').exists():continue
            a=np.load(c/'ps1'/'images.npz')
            for key0 in ['requested','images']:
                data[key0].append(pd.read_csv(c/'ps1'/(key0+'.csv')).assign(case=key))
            z=a['stats']
            assert z.shape==(429,241) and not np.isnan(z).any() and abs(a['grid'][120])<1e-6
            data['stack'].append(pd.DataFrame(dict(dx=a['offsets'][:,0],dy=a['offsets'][:,1],
                fixed=z[:,120],peak=z.max(axis=1),mode=a['grid'][z.argmax(axis=1)])).assign(case=key))
    for key,b in data.items():
        pd.concat(b,ignore_index=True).to_csv(name(key),index=False)
    # Deduplicate identically supported fits that came from different blocks.
    q=pd.concat([pd.read_csv(p,usecols=['ids']).assign(block=p.parent.name)
                 for p in sorted(folder.glob('*/trials.csv'))])
    q[q.ids.duplicated(False)].to_csv(name('duplicates'),index=False)


def report(refit=True):
    a=pd.read_csv(name('counts'))
    for v in [a[a.tile!=56],a[a.tile==56]]:
        print('fields',v.tile.nunique(),'blocks',len(v),'refined',v.refined.sum(),'predicted',v.predictions.sum(),
              'trials',v.trials.sum(),'passed',v.passes.sum())
        print('aligned and shifted hits',v.filter(regex='^hits').sum().to_list())
    dup=pd.read_csv(name('duplicates'))
    print('duplicate trials from dense blocks',dup.ids.duplicated().sum())
    d=pd.read_csv(name('positions'))
    s=pd.read_csv(name('trials'))
    assert s.ids.is_unique and s.case.is_unique and len(s)==a.passes.sum()
    if refit:
        for _,r in s.iterrows():
            q=d[d.case==r['case']].sort_values('mjd')
            assert sorted(q.id)==sorted(r.ids.split())
            result=holdout(q,r.t0,r[['initial_'+k for k in cols]].to_numpy(dtype=float))
            assert abs(result['hold']-r.hold)<.002 and abs(result['rms']-r.rms)<.0005
        print('replayed',len(s),'five-night fits',flush=True)
    m=pd.read_csv(name('matches'))
    print('SkyBoT coincidences',m.case.nunique(),'cases',len(m),'positions','min speed',m.speed.min(),'max offset',m.offset.max())
    fast=pd.read_csv(name('fast'))
    support=pd.read_csv(name('support'))
    for r in fast.itertuples():
        e=support[support.case==r.case].set_index('id').loc[r.support.split()]
        v=d[(d.case==r.case)&(d.id==r.id)].iloc[0]
        t=(e.mjd.to_numpy()-v.mjd)*24
        sky=vec(v.ra,v.dec)
        offset=(vec(e.ra,e.dec)-sky)@basis(sky)[:2].T*AS
        fit=np.linalg.lstsq(np.column_stack([np.ones(len(t)),t]),offset,rcond=None)[0]
        assert abs(norm(fit[0])-r.miss)<.001 and abs(norm(fit[1])-r.speed)<.001
    print('fast tracks',fast.case.nunique(),'cases, min speed',fast.speed.min(),'max miss',fast.miss.max())
    misses=pd.read_csv(name('independent'))
    z=pd.read_csv(name('stack'))
    b=pd.read_csv(name('images'))
    assert set(s[s.tile==56].case)==set(z.case)|set(fast.case)|set(m.case)
    print('images',len(b),'finite',b.fixed.count(),'cases',b.case.nunique())
    for k,g in z.groupby('case'):
        u=s[s.case==k].iloc[0]
        nights=d[d.case==k].mjd.values
        other=misses[misses.case==k]
        unused=other[np.min(abs(other.mjd.values[:,None]-nights),axis=1)>.5]
        print(k,'au',round(u.r,2),'dV',round(u.dV,2),'DECam',round(unused.sep.min(),2),
              'PS1',b[b.case==k].fixed.count(),'fixed',round(g.fixed.iloc[0],3),'controls',sum(g.fixed.iloc[1:]>=g.fixed.iloc[0]),
              'maximum',round(g.peak.iloc[0],3),'controls',sum(g.peak.iloc[1:]>=g.peak.iloc[0]))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--snapshot',action='store_true')
    p.add_argument('--quick',action='store_true')
    a=p.parse_args()
    if a.snapshot:snapshot()
    report(not a.quick)
