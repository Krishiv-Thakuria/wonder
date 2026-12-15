"""Check coverage, shared alert IDs and the case inventory of the inner windows."""
from rubin_within_prior import *
def inventory(freeze):
    prefix=here/'within-inventory.csv'
    if freeze:
        records=[]
        for key,r,d,name in screen():
            y=d[['measurement_id','utc','ra','dec','V','key','prior','visit']].copy()
            y['comparison']=name
            y['approx']=r.gap
            y['H_proxy']=r.H
            y['r']=r.r
            y['rms']=r.rms
            records.append(y)
        pd.concat(records,ignore_index=True).to_csv(prefix,index=False)
        stats=[]
        for f in sorted(out.glob('???-?.done')):
            v=json.loads(f.read_text())
            if v is None:v=dict(n=0,kept=0,count=[0]*5)
            values=v.pop('count')
            stats.append(dict(field=f.stem,**v,**{f'count{ix}':h for ix,h in enumerate(values)}))
        pd.DataFrame(stats).to_csv(here/'within-counts.csv',index=False)
    d=pd.read_csv(prefix)
    counts=pd.read_csv(here/'within-counts.csv')
    t=pd.read_csv(here/'within-detections.csv')
    print('fields',counts.field.str[:3].nunique(),'trials',len(counts),'none',sum(counts.n==0))
    print('inventory',d.key.nunique(),len(d),d.measurement_id.nunique(),'compared',sum(d.prior),
          'all',d.groupby('key').prior.all().sum(),'none',sum(~d.groupby('key').prior.any()))
    if freeze:
        w,a=sources()
        assert np.array_equal(d.measurement_id.isin(a.diaSourceId),d.prior)
    extra=d[~d.prior&~d.measurement_id.isin(t.measurement_id)]
    print('other alerts',len(extra))
    for k,u in extra.groupby('key'):
        print(k,len(u),u.utc.astype(int).nunique(),u.comparison.iloc[0],u.approx.iloc[0],u.H_proxy.iloc[0],np.ptp(u.utc))
    for k,g in t.groupby('key'):
        assert set(g.measurement_id)==set(d[d.key==k].measurement_id)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    inventory(p.parse_args().freeze)
