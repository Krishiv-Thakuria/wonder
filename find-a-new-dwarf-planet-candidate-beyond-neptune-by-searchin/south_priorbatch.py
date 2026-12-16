"""Bulk asteroid checks for the most promising mixed southern paths."""
from south_integrate import *
from south_crossfields import area
from sky_drift import stop
base=directory/'batch'

def targets():
    d=[]
    # Names are relative to the search contributing the position.
    for label in ['edges-clean','middle-clean']:
        for p in sorted((area/label).glob('*/states.csv.gz')):
            w=p.parent
            a=pd.read_csv(p)
            s=pd.read_csv(w/'seeds.csv.gz').set_index('idx')
            ids=a.loc[(a.H<5.95)&(a.rms<.265)&(a.spread<1.08),['i','j','k','l']].to_numpy()
            if len(ids):d.append(s.loc[np.unique(ids)])
            if (w/'hits.csv').exists():
                h=pd.read_csv(w/'hits.csv')
                d.append(h)
                d.append(s.loc[np.unique(a.iloc[h.row][['i','j','k','l']].to_numpy())])
    p=Path('measurements/three-season-mixed')
    a=pd.read_csv(p/'verified.csv.gz')
    s=pd.read_csv(p/'seeds.csv.gz')
    ids=set(' '.join(a.ids).split())
    d.append(s[s.id.isin(ids)])
    z=pd.read_csv(p/'associations.csv.gz')
    d.append(z[z.oid.isin(ids)].assign(id=z.candid.astype(str),code='I41',V=z.magpsf))
    p=Path('measurements/southern-forecast')
    d.append(pd.read_csv(p/'original.csv',dtype={'code':str,'source':str}).rename(columns={'source':'id'}))
    from sky_driftfit import measure
    s=measure(pd.read_csv(p/'frames.csv'))
    d.append(s.assign(id='SM'+s.object_id.astype(str),code='Q55'))
    # Check ongoing short-arc searches in the same pass.
    keys=['id','code','mjd','ra','dec','V']
    t=pd.concat([v[keys] for v in d],ignore_index=True)
    t=t[t.mjd.between(55800.,61500.)].drop_duplicates(['id','mjd','code'])
    return t.reset_index(drop=True)

def batch(p=base,name='NUMBR',step=4.,size=26000,minutes=89):
    if stop():return
    start=time.monotonic()
    p.mkdir(exist_ok=True)
    f=p/'targets.csv.gz'
    if not f.exists():targets().to_csv(f,index=False)
    d=pd.read_csv(f,dtype={'id':str,'code':str})
    table=read(name)
    epoch=table.epoch.mode().iat[0]
    a=table[(table.epoch==epoch)&(table.a*(1.-table.e)>1.53)&(table.a<15.)].copy()
    print('targets',len(d),'time',d.mjd.min(),d.mjd.max(),'asteroids',len(table),'epoch',epoch,'usable',len(a),flush=True)
    out=p/name
    fn=compile_code(out)
    systems=list(prepare(d,epoch,step))
    for k in range(0,len(a),size):
        if stop() or (p/'stop').exists() or time.monotonic()-start>minutes*60:return
        f=out/(str(k)+'.csv')
        if f.exists():continue
        b=a.iloc[k:k+size]
        t=scan(fn,out,systems,b,window=24.,angular=.2)
        if len(t):t.to_csv(f,index=False)
        else:f.write_text('query,particle,arcsec,distance,object,idx,H\n')
        print(k,'time',round(time.monotonic()-start,1),'hits',len(t),flush=True)
        if len(t):
            u=d.iloc[t.idx].copy().assign(label=t.object.to_numpy(),gap=t.arcsec.to_numpy())
            print(u[u.id.isin(['110621_16248','111133_17025','111645_14301','SM2174414412','111134_13493'])].to_string(index=False) if u.id.isin(['110621_16248','111133_17025','111645_14301','SM2174414412','111134_13493']).any() else '',flush=True)
if __name__=='__main__':batch()
