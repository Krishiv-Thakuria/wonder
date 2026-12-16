"""Count distinct detections behind fourth-night matches, including repeated predictions of one body."""
from decam_colorcheck import *
def votes(w,ex,cat):
    h=pd.read_csv(w/'hits.csv')
    h=h[h.control==0].copy()
    z=pd.read_csv(w/'seeds.csv.gz')
    h['ids']=z.ids.to_numpy()[h.trial]+' '+h.id
    groups=set(' '.join(h.ids).split())
    m=timed(pd.read_csv(w/'recover'/'measure.csv.gz'),ex)
    assert set(m.objectid)==groups
    a=screen(m,groups,cat)
    q=a[a.worst<1.5].set_index('id')
    print('centers',len(h),'unique sets',len(set(tuple(sorted(v.split())) for v in h.ids)),'measured',len(a),'matched',q.name.value_counts().to_dict(),flush=True)
    name=q.name.mode().iat[0]
    keys=set(q.index[q.name==name])
    h['repeat']=h.ids.map(lambda v:len(set(v.split())&keys))
    t=m[m.objectid.isin(keys)]
    print(name,'measurements',len(t),'nights',t.mjd.astype(int).nunique(),'span',t.mjd.max()-t.mjd.min(),'worst',q[q.name==name].worst.max(),'uses',h.repeat.value_counts().to_dict())
    print(h[h.repeat==0][['trial','ids','sep','dV']].head(8).round(3).to_string(index=False))
    return h,a
def collect(w):
    h=pd.read_csv(w/'hits.csv')
    h=h[h.control==0]
    z=pd.read_csv(w/'seeds.csv.gz')
    groups=set(h.id)|set(' '.join(z.loc[h.trial,'ids']).split())
    x=pd.read_csv(work/'004'/'positions.csv.gz')
    u=x[x.id.isin(groups)]
    assert len(u)==len(groups)<=156
    folder=w/'recover'
    folder.mkdir(exist_ok=True)
    measure(u,folder)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--live',action='store_true')
    w=work/'union-4'
    if parser.parse_args().live:collect(w)
    h,a=votes(w,all_visits(),Catalog())
    h.to_csv(w/'recover'/'votes.csv.gz',index=False)
    a.to_csv(w/'recover'/'bodies.csv',index=False)
