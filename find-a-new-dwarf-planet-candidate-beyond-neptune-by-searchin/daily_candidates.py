"""Crossmatch all stored Cartesian hypotheses to the latest additions to the ITF."""
from daily_fourfit import *
from sky import earth,observer,tdb,stations
from orbit import Gravity
from scipy.spatial import cKDTree
from pathlib import Path
import gzip
def archive():
    manifest=available/'screen-list.txt'
    files=manifest.read_text().splitlines() if manifest.exists() else subprocess.check_output(
         ['git','ls-tree','-r','--name-only','-z','cda59163ba0cebb9c156b0a471bef6aee792612e','measurements']
         ).decode().strip('\0').split('\0')
    parts=[];used=[]
    keys=cols+['epoch']
    for path in files:
        if not path.endswith(('.csv','.csv.gz')):continue
        with (gzip.open(path,'rt') if path.endswith('.gz') else open(path)) as f:
            fields=f.readline()
        if not set(keys).issubset(fields.strip().split(',')):continue
        a=pd.read_csv(path,usecols=keys)
        for k in keys:a[k]=pd.to_numeric(a[k],errors='coerce')
        a['file']=path
        a['row']=np.arange(len(a))
        parts.append(a[keys+['file','row']]);used.append(path)
    if not manifest.exists():(inc/'screen-list.txt').write_text(''.join(path+'\n' for path in used))
    d=pd.concat(parts,ignore_index=True).dropna().drop_duplicates(subset=keys).reset_index(drop=True)
    s=d[cols].to_numpy()
    ok=negative(s)&(norm(s[:,:3])>22.)&(norm(s[:,:3])<2000.)&d.epoch.between(40000.,65000.).to_numpy()
    print(len(parts),'files',len(d),'distinct',sum(ok),'eligible',flush=True)
    return d[ok].reset_index(drop=True)
def search():
    d=archive()
    raw=read()
    valid=np.isin(raw['code'],list(stations()))
    a=raw[valid]
    truth=vec(a['ra'],a['dec'])
    idx=np.floor(a['mjd']).astype(int)
    days=np.unique(idx)
    s=d[cols].to_numpy()
    epoch=d.epoch.to_numpy()
    result=[]
    for k in range(0,len(days),4):
        if (ROOT/'halt').exists() or (latest/'stop').exists():return
        interval=tdb(days[k:k+4]+.5)
        u=predict(s,interval[None]-epoch[:,None],earth(interval))[0]
        for j in range(len(interval)):
            ii=np.flatnonzero(idx==days[k+j])
            tree=cKDTree(u[:,j])
            obs=cKDTree(truth[ii])
            q=tree.sparse_distance_matrix(obs,220./AS,output_type='ndarray')
            if not len(q):continue
            m=q['i'];r=ii[q['j']]
            # Compute individual times only on a small subset. Cache
            # topocentric positions by input row.
            for x,y in zip(m,r):result.append((x,y))
        if k%40==0:print(k,len(days),len(result),time.ctime(),flush=True)
    if not result:return
    m,r=np.array(result).T
    pos=observer(a['mjd'],a['code'])
    tau=tdb(a['mjd'])
    from sky import drift,C
    dist=[]
    for k in range(0,len(r),24000):
        i=m[k:k+24000];j=r[k:k+24000]
        dt=tau[j]-epoch[i]
        lag=dt-norm(s[i,:3])/C
        for _ in range(3):
            v=drift(s[i],lag)-pos[j]
            lag=dt-norm(v)/C
        dist.append(AS*norm(unit(v)-truth[j]))
    gap=np.concatenate(dist)
    matches=pd.DataFrame(dict(model=m,obs=r,arcsec=gap,line=a['line'][r],name=np.char.strip(a['name'][r].astype(str)),
                mjd=a['mjd'][r],site=a['code'][r].astype(str)))
    matches=matches[matches.arcsec<50.].sort_values('arcsec')
    matches.to_csv(inc/'screen.csv.gz',index=False)
    d.iloc[matches.model.unique()].rename_axis('model').reset_index().to_csv(inc/'prior-trials.csv.gz',index=False)
    print('pairs',len(gap),'within',[(k,int(sum(matches.arcsec<k)),matches[matches.arcsec<k].name.nunique())
            for k in [1.,3.,10.,50.]],flush=True)
    b=matches.drop_duplicates(subset=['name']).head(18).copy()
    b['file']=d.file.to_numpy()[b.model]
    print(b[['name','mjd','arcsec','file']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':search()
