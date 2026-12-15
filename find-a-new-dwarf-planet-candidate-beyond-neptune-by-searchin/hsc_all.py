"""Measure all isolated Subaru groups and preserve their individual positions."""
from daily_moon import *
from tracks import tracklets
from anchors import colors
from scipy.spatial import cKDTree
area=root/'subaru'
def build():
    area.mkdir(exist_ok=True,parents=True)
    if (ROOT/'halt').exists() or (area/'stop').exists():return
    a=rows()
    x=a[a['code']==b'T09']
    y=np.fromfile(root/'added.bin',dtype=dtype)
    y=y[y['code']==b'T09']
    # Preserve original rows for reproducibility, including the recent removals.
    print('original',len(x),'added',len(y),flush=True)
    u=np.concatenate([x,y])
    d,ix=tracklets(u,distant=True)
    print('measured',len(d),d.n.value_counts().head().to_dict(),flush=True)
    d=d[d.rms<.43].copy()
    span=d['n'].to_numpy()
    start=np.r_[0,np.cumsum(span)[:-1]]
    j=np.arange(sum(span))+np.repeat(d.start.to_numpy()-start,span)
    obs=u[ix[j]]
    d['start']=start
    d['band']=obs['band'][start].astype(str)
    d['V']=d.mag+d.band.map(colors).fillna(.2)
    d['added']=ix[j[start]]>=len(x)
    d['uid']=np.arange(len(d))
    d['night']=d.mjd.astype(int)
    d['S']=d.speed*d.lever/np.maximum(.14,d.rms)
    d['travel']=d.speed*d.hours
    obs.tofile(area/'optical.bin')
    d.to_csv(area/'all.csv.gz',index=False)
    print('kept',len(d),'sky days',d.night.nunique(),flush=True)
    print(d.groupby(pd.cut(d.speed,[0,1,2,4,6,8,20,1e6])).agg(n=('name','size'),distinct=('night','nunique'),mr=('rms','median'),ms=('S','median'),hours=('hours','median'),v=('V','median')).round(3))
def get():
    return pd.read_csv(area/'all.csv.gz'),np.memmap(area/'optical.bin',dtype=dtype,mode='r')
def positions(a,ix):
    d=pd.DataFrame(np.concatenate([ix[i.start:i.start+i.n] for i in a.itertuples()]))
    for k in ['name','code','band']:d[k]=d[k].str.decode('ascii').str.strip()
    d['uid']=np.repeat(a.uid.to_numpy(),a.n.to_numpy())
    d['V']=d.mag+d.band.map(colors).fillna(.2)
    return d.sort_values('mjd').reset_index(drop=True)
if __name__=='__main__':build()
