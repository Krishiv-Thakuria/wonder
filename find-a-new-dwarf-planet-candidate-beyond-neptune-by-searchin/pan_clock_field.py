"""Evaluate the original visit filter in additional Pan-STARRS pointings."""
from pan_clock_hold import *
from pan_cadence import distance
sample=[8,18,27,46,84,87,107,113]
def freeze():
    means=[]
    times=[]
    detections=[]
    failures=[]
    for tile in sample:
        timegrid=np.unique(solo(tile).mjd)
        times.append(pd.DataFrame(dict(tile=tile,time=timegrid)))
        groups=targets(tile).head(40)
        print(tile,len(groups),flush=True)
        for r in groups.itertuples(index=False):
            try:
                x=sources([r.objID])
                detections.append(x[['objID','detectID','obsTime','imageID']].assign(tile=tile))
            except Exception as e:
                if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:raise
                failures.append(r.objID)
                print('missing',tile,r.objID,type(e).__name__,flush=True)
                if len(failures)>2:raise
        means.append(groups)
    for label,b in [('times',times),('groups',means),('detections',detections)]:
        pd.concat(b,ignore_index=True).to_csv(base/f'ps-fields-{label}.csv',index=False)
def replay():
    def get(k):return pd.read_csv(base/f'ps-fields-{k}.csv')
    t=get('times')
    x=get('groups')
    d=get('detections')
    assert x.objID.is_unique and d.detectID.is_unique
    for i,y in x.groupby('tile'):
        delta=distance(y.mjd.to_numpy(),t.time[t.tile==i].to_numpy())
        np.testing.assert_allclose(delta,y.dt,atol=1.e-8)
    a=d.merge(x,on=['tile','objID'],validate='many_to_one')
    a['gap']=abs(a.obsTime-a.mjd)
    q=a.groupby('objID',sort=False).gap.min()
    z=x.assign(minimum=x.objID.map(q),returned=x.objID.map(a.objID.value_counts()))
    print('tried',len(z),'available',int(sum(z.minimum.notna())),'individual',len(d),
          'complete counts',sum(z.nDetections==z.returned))
    u=z[z.minimum.notna()]
    err=(u.minimum>.2)!=(u.dt>.022)
    print(pd.crosstab(u.minimum>.2,u.dt>.022))
    print(u[err].round(6).to_string(index=False))
    print('reject beyond 1d',sum((u.minimum>1.)&(u.dt>.022)),'of',sum(u.minimum>1.))
    print('min unsupported',u.minimum[u.minimum>.2].min(),'largest dt accepted',u.dt[u.minimum<=.2].max())
    print('closest within 30min',sum(u.minimum<=1./48.),'missed',sum((u.minimum<=1./48.)&(u.dt>.022)))
    return z
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    replay()
