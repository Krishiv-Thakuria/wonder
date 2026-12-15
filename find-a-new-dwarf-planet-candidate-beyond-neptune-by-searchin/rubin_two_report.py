"""Reproduce two-night motions and compare those IDs against existing recoveries."""
from rubin_two_rates import *
from rubin_prior import sources
from pathlib import Path
dest=Path('measurements')
def freeze():
    checks=[]
    hits=[]
    visits=[]
    for kind in ['bright','sky','late']:
        for p in sorted(out.glob(kind+'-*/done.json')):
            b=json.loads(p.read_text())
            if kind=='bright' and b['tile']>=90:continue
            if kind=='late' and b['tile']>=35:continue
            counts=b.pop('counts')
            checks.append(dict(kind=kind,**b,**dict(zip(['pairs','cross','grid','seeds'],counts))))
            if b['results']:
                hits.append(pd.read_csv(p.parent/'fits.csv').assign(kind=kind))
                visits.append(pd.read_csv(p.parent/'visits.csv.gz').assign(kind=kind))
    pd.DataFrame(checks).to_csv(dest/'two-rates-counts.csv',index=False)
    pd.concat(hits).to_csv(dest/'two-rates-fits.csv',index=False)
    pd.concat(visits).to_csv(dest/'two-rates-visits.csv',index=False)
def run():
    s,a,b=[pd.read_csv(dest/f'two-rates-{tag}.csv') for tag in ['counts','fits','visits']]
    print(s.groupby('kind').agg(fields=('tile','size'),initial=('raw','sum'),clean=('n','sum'),first=('pairs','sum'),cross=('cross','sum'),grid=('grid','sum'),final=('results','sum')).to_string())
    assert len(a)==s.results.sum()
    _,prior=sources()
    previous=pd.read_csv(dest/'within-inventory.csv')
    for i,r in a.iterrows():
        u=b[(b.kind==r.kind)&(b.tile==r.tile)&(b.case==r.case)].sort_values('utc')
        z=u[u.seed].copy()
        assert len(z)==4
        f=solve(z,r.r0)
        y=at(f,u)
        np.testing.assert_allclose(y.dist,u.dist,atol=.002)
        extra=y[~y.seed]
        trained=u[u.seed].utc.astype(int).unique()
        earlier=extra[~extra.utc.astype(int).isin(trained)]
        h=solve(y,elements(f.state)['r'])
        assert abs(h.rms-r.rms)<.0002
        print('tile',r.tile,r.case,'object',r.near,'original RMS',round(f.rms,4),'span',np.ptp(z.utc),
              'seed r',elements(f.state)['r'],'fit r',elements(h.state)['r'],'H proxy',r.H,flush=True)
        print('extra visits',len(extra),'max',max(extra.dist),'new-night visits',len(earlier),'max',earlier.dist.max())
        print('prior IDs',sum(u.measurement_id.isin(prior.diaSourceId)),'of',len(u),'previous',sum(u.measurement_id.isin(previous.measurement_id)))
    t=b.drop_duplicates('measurement_id')
    print('unique',len(t),'previous',sum(t.measurement_id.isin(previous.measurement_id)),
          'published',sum(t.measurement_id.isin(prior.diaSourceId)))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    run()
