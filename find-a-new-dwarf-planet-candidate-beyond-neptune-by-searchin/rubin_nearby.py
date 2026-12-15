"""Direct checks of the highest-support six-night tracks and ambiguous triplets."""
from rubin_nodefit import *
from rubin_drift import centered,assess
from rubin_dk64 import at
from pathlib import Path
saved=Path('measurements')
def collect():
    frames=[]
    pts=[]
    stats=[]
    for tile in range(9):
        w=six/f'normal-{tile}'
        k=w/'fast'
        info=json.loads((w/'triples-2-7.json').read_text())
        info.update(json.loads((k/'examined.json').read_text()))
        for field,num in zip(['pairs','admissible','middle','triples'],info.pop('counts')):info[field]=num
        stats.append(info)
        if info['accepted']:
            frames.append(pd.read_csv(k/'fits.csv'))
            pts.append(pd.read_csv(k/'used.csv.gz'))
    return pd.concat(frames,ignore_index=True),pd.concat(pts,ignore_index=True),pd.DataFrame(stats)

def unique(f,b):
    keys=set()
    for p in f.itertuples():
        q=b[(b.tile==p.tile)&(b.case==p.case)].copy()
        ids=tuple(sorted(q.measurement_id))
        if ids in keys:continue
        keys.add(ids)
        yield p,q

def inspect(p,q,d):
    for day,a in q.groupby(q.utc.astype(int)):
        r=a.sort_values('utc').iloc[0]
        other=d[(abs(d.utc-r.utc)<.35)&(abs(d.V-r.V)<1.3)]
        x=centered(r,other)
        y=x[(x.distance<30.)&(x.distance<abs(x.hours)*110.+.6)]
        print(p.tile,p.case,day,'input',len(a),'nearby',len(y),'same DIA',sum(y.oid==r.oid),flush=True)
        z=y[y.oid==r.oid]
        if len(z)>=2:print('motion',np.round(assess(z),3),flush=True)
        if len(y)<13:print(y.sort_values('utc')[['hours','x','y','V']].round(3).to_string(index=False),flush=True)

def neighbors():
    f,b,s=collect()
    print('stats',s[['nodes','pairs','admissible','middle','triples','groups','tested','accepted']].sum().to_dict(),flush=True)
    print('objects',len(f),'unique',len(list(unique(f,b))),flush=True)
    blocks=[]
    for p,q in unique(f,b):
        if p.sep<4.:continue
        for tile in range(9):
            a=block(tile)
            gap=cKDTree(vec(q.ra,q.dec)).query(vec(a.ra,a.dec))[0]*AS
            u=a[gap<42].copy()
            if len(u):blocks.append(u.assign(tile=p.tile,case=p.case))
    d=pd.concat(blocks,ignore_index=True).drop_duplicates(['tile','case','measurement_id'])
    d.to_csv(six/'neighbors.csv',index=False)
    for p,q in unique(f,b):
        if p.sep>4:inspect(p,q,d[(d.tile==p.tile)&(d.case==p.case)])

if __name__=='__main__':neighbors()
