"""Predict single-exposure Pan-STARRS entries using only multi-detection groups."""
from pan_isolated import *
from pan_search import keys,match,predict,inspect,site,out
from pan_closer import where
from scipy.spatial import cKDTree
def merge(i):
    targets=solo(i)
    field=fields()[i]
    d=prepare(fetch(*field))
    # A detection cannot be both a singleton and in a multi-row group.
    assert not d.id.isin(targets.id).any()
    files=[w/f'{i:03d}'/'seeds.csv.gz' for w in (out,where)]
    candidates=[]
    for p in files:
        if p.exists():
            a=pd.read_csv(p)
            if len(a):candidates.append(a)
    if not candidates:return d,targets,None
    z=pd.concat(candidates,ignore_index=True).drop_duplicates('ids').reset_index(drop=True)
    z[keys]=d.reset_index().set_index('id').loc[' '.join(z.ids).split()]['index'].values.reshape(-1,len(keys))
    return d,targets,z

def run(i,lib,cat):
    w=work/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    d,x,a=merge(i)
    print('begin',i,len(d),len(x),len(a) if a is not None else 0,flush=True)
    if a is None or not len(x):return dict(tile=i,size=len(x))
    h,count=match(lib,x,a,fields()[i],w,window=2050.,station=site,seeds=d)
    nh=[0]*9
    nresult=0
    if len(h):
        h=h[h.sep<1.25].copy()
        nh=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
        print('near',i,nh,flush=True)
        h.to_csv(w/'hits.csv',index=False)
        if len(h) and nh[0]:
            allrows=pd.concat([d,x],ignore_index=True)
            r=inspect(a,allrows,h,cat)
            nresult=len(r)
            if nresult:
                r.to_csv(w/'orbits.csv',index=False)
                allrows[allrows.id.isin(' '.join(r.ids).split())].to_csv(w/'positions.csv',index=False)
    return dict(tile=i,size=len(x),groups=len(d),candidates=len(a),tested=int(count[1]),hits=nh,results=nresult)
def follow(minutes):
    end=time.monotonic()+60*minutes
    lib=predict(work)
    cat=Catalog()
    while True:
        for item in sorted(work.glob('???.json')):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            i=int(item.stem)
            f=work/f'{i:03d}'/'stats.json'
            if f.exists():continue
            if not (dest/f'{i:03d}'/'stats.json').exists():continue
            info=run(i,lib,cat)
            print('done',info,flush=True)
            f.write_text(json.dumps(info))
        if time.monotonic()>=end:return
        time.sleep(41)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    follow(p.parse_args().minutes)
