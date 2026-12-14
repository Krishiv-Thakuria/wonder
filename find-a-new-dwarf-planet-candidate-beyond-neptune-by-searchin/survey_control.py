"""Audit losses against predicted crossings of catalogued distant bodies."""
from survey_expected import *
from survey_download import fields
import time, argparse

def audit(cat,sky,g,xy,tree,tile,field):
    ra,dec,r=field
    sub=tree.query_ball_point(vec(ra,dec),(r+.06)*3600/AS)
    if not len(sub):return None
    q=g.iloc[sub].copy()
    out=[]
    for i,d in q.groupby('index'):
        d=d.copy()
        p,dist=exact(cat,int(i),d.mid.values)
        d['x'],d['y']=p.T
        d['rho']=dist
        out.append(d)
    if not out:return None
    d=pd.concat(out,ignore_index=True)
    uv=vec(d.x,d.y)
    d['off']=norm(uv-vec(ra,dec))*AS/3600
    d['cam']=norm(uv-xy[d.row.to_numpy().astype(int)])*AS/3600
    d=d[(d.off<=r)&(d.cam<=1.10)].reset_index(drop=True)
    if not len(d):return d
    raw=pd.read_csv(ROOT/'fields'/f'{tile:04d}.csv.gz')
    kept=pd.read_csv(ROOT/'pairs'/f'{tile:04d}.sources.csv.bz2')
    # Correlate only detections from the matching exposure.
    coord=vec(raw.ra,raw.dec)
    src=cKDTree(coord)
    rows=[]
    for k,a in d.iterrows():
        u=vec(a.x,a.y)
        ids=np.array(src.query_ball_point(u,6./AS),dtype=int)
        ex=sky.mjd.iloc[int(a.row)]
        ids=ids[abs(raw.mjd.values[ids]-ex)<.000005]
        if len(ids):
            sep=AS*norm(coord[ids]-u)
            j=ids[np.argmin(sep)]
            rows.append((raw.id.iloc[j],sep.min(),float(raw.mag.iloc[j])))
        else:rows.append(('',np.nan,np.nan))
    d[['id','sepNSC','magNSC']]=rows
    d['match']=d.sepNSC<1.
    d['kept']=d.id.isin(kept.id)&d.match
    d['tile']=tile
    return d


def report(w):
    d=w[(w.margin>0)&(w.cam<.9)]
    print('predicted',len(d),'names',d.name.nunique(),'raw',sum(d.match),'selected',sum(d.kept))
    print(d.groupby('filter')[['match','kept']].agg(['sum','size','mean']).round(3).to_string())
    y=[]
    for (tile,name),v in w[w.kept].groupby(['tile','name']):
        t=np.unique(v.day)
        mx=(np.searchsorted(t,t+130)-np.arange(len(t))).max()
        y.append(dict(tile=tile,name=name,observations=len(v),nights=len(t),best=mx,
                      H=v.H.iloc[0],median=v.sepNSC.median()))
    if y:
        print(pd.DataFrame(y).sort_values(['best','observations'],ascending=False).head(12).round(3).to_string(index=False))
    return d


def watch(minutes):
    end=time.time()+minutes*60
    cat=Catalog()
    sky=exposures().sort_values('mjd').reset_index(drop=True)
    xy=vec(sky.ra,sky.dec)
    g=pd.read_csv(ROOT/'expected.csv.gz')
    tree=cKDTree(vec(g.ra,g.dec))
    path=ROOT/'truth'
    path.mkdir(exist_ok=True)
    skip=set()
    while True:
        for tile,field in fields():
            f=path/f'{tile:04d}.csv.gz'
            if f.exists() or tile in skip or not (ROOT/'pairs'/f'{tile:04d}.json').exists():continue
            try:
                d=audit(cat,sky,g,xy,tree,tile,field)
                if d is not None and len(d):
                    d.to_csv(f,index=False)
                    print(tile,len(d),'matched',sum(d.match),'used',sum(d.kept),flush=True)
                else:skip.add(tile)
            except Exception as e:
                print(tile,'failed',repr(e)[:150],flush=True)
                skip.add(tile)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(35)
    q=alltruth()
    if len(q):report(q)


def alltruth():
    return pd.concat([pd.read_csv(p) for p in sorted((ROOT/'truth').glob('*.csv.gz'))],
                     ignore_index=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--report',action='store_true')
    opt=cli.parse_args()
    if opt.report:report(alltruth())
    else:watch(opt.minutes)
