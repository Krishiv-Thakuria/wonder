"""Reproduce the lower-flux six tracks, the TQ454 recovery and the Sloan rejection."""
from xmm_tq import *
from xmm_faint import first
import rubin_prior

def freeze():
    cat=update()
    d0,r0=first()
    pos=[]
    seeds=[]
    combined=[]
    for label,r,d in unpack(final=1):
        key=tag(label,r)
        pos.append(d.assign(key=key,bright=d.measurement_id.isin(d0.measurement_id)))
        seed=r.to_dict()
        seed['key']=key
        seeds.append(seed)
        combined.append(near(cat,d).assign(key=key))
    pd.concat(pos,ignore_index=True).to_csv(saved/'xlow-positions.csv',index=False)
    pd.DataFrame(seeds).to_csv(saved/'xlow-seeds.csv',index=False)
    pd.concat(combined,ignore_index=True).to_csv(saved/'xlow-known.csv',index=False)
    past().to_csv(saved/'xlow-tq454.csv',index=False)
    early=rubin_prior.sources()[1]
    earlier=early[(early.designation=='2015 TQ454')|early.diaSourceId.isin(pd.concat(pos).measurement_id)]
    earlier.to_csv(saved/'xlow-cerati.csv',index=False)
    for src,dest in [('prior-000-0-3','sloan'),('s14c7e-deep','deep')]:
        (saved/f'xlow-{dest}.csv').write_bytes((output/(src+'.csv')).read_bytes())
    items=[]
    for fn in ('000.json','000-0.done','000-1.done'):
        items.append(json.loads((output/fn).read_text()))
    (saved/'xlow-counts.json').write_text(json.dumps(items,indent=2)+'\n')

def check(images=False,prior=False):
    def load(key):return pd.read_csv(saved/f'xlow-{key}.csv')
    obs=load('positions')
    seed=load('seeds')
    nn=load('known')
    prior_data=load('cerati')
    if prior:
        full=rubin_prior.sources()[1]
        assert set(full[full.diaSourceId.isin(obs.measurement_id)].diaSourceId)==set(prior_data.diaSourceId)
    a,m,n=json.loads((saved/'xlow-counts.json').read_text())
    assert a['kept']==m['n']==n['n'] and m['kept']+n['kept']==14
    assert len(obs)==obs.measurement_id.nunique()==78
    assert obs.ssobjectid.fillna(0).eq(0).all() and not (obs.isnegative|obs.isdipole).any()
    print('field',a['n'],a['kept'],m['count'],n['count'])
    for key,d in obs.groupby('key'):
        d=d.sort_values('utc').reset_index(drop=True)
        assert d.visit.is_unique
        r=seed[seed.key==key].iloc[0]
        f=force(d,r)
        assert abs(solve(d,r.r).rms-r.rms)<.00001
        s=nn[nn.key==key]
        nm,u,v=compare(s,d)
        print(key,'n',len(d),'nights',d.utc.astype(int).nunique(),'days',round(np.ptp(d.utc),4),
            'r',round(elements(f.state)['r'],4),'rms',round(f.rms,4),'closest',nm,round(u,3),flush=True)
        diameter(f,d)
        if key=='000-0-1':
            b=load('tq454')
            assert len(b)==7 and d.measurement_id.isin(prior_data.diaSourceId).sum()==6
            known_test(b,d,s)
            g=test_later(b,d,s,prior_data)
            y=at(g,d[~d.measurement_id.isin(prior_data.diaSourceId)])
            assert y.dist.max()<.07
        if key=='000-0-3':
            g=force(d[d.bright],r)
            extra=at(g,d[~d.bright])
            print('five brighter predict',extra.dist.round(4).tolist(),flush=True)
            assert extra.dist.iloc[:4].max()<.23 and extra.dist.iloc[4]>5
            old=load('sloan')
            assert repeat(old,f,d)==1
            b=old[old.name=='s14c7e'].sort_values('mjd')
            h=examine(d,r,b)
            s=load('deep')
            assert len(s)==4 and s.sn.min()>25 and s.sep.max()<.19
            print(s.round(3).to_string(index=False),flush=True)
            if images:
                z=analyze(SimpleNamespace(id='xls-s14c7e',ra=b.ra.mean(),dec=b.dec.mean()))
                np.testing.assert_allclose(z[['sn','peak','sep']],s[['sn','peak','sep']],atol=.005)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--images',action='store_true')
    p.add_argument('--prior',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check(a.images,a.prior)
