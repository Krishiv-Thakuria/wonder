"""Project four-point orbits beyond their original NSC cone into neighboring pointings."""
from four_close import *
from north_search import sample
from ztf_extra import cols
from survey_download import fields
from sky import SYSTEM
cross=base/'cross'
def pointings():
    for i,r in fields():
        p=ROOT/'fields'/f'{i:04d}.csv.gz'
        if p.exists():yield f'fields-{i:03d}',p,r
    for tag in ['outer','galactic']:
        for row in pd.read_csv(ROOT/tag/'fields.csv').itertuples():
            p=ROOT/tag/f'{row.tile:03d}.csv.gz'
            if p.exists():yield f'{tag}-{row.tile:03d}',p,(row.ra,row.dec,row.radius)
def paths(ex,which='full'):
    cross.mkdir(exist_ok=True,parents=True)
    ref=cross/f'{which}-paths.csv.gz'
    pos=cross/f'{which}-source.csv.gz'
    if ref.exists() and pos.exists():return pd.read_csv(ref),pd.read_csv(pos)
    files=dict((key,(p,f)) for key,p,f in pointings())
    results=[]
    observations=[]
    for name in areas:
        area=name.split('-')[0]
        folder=base/name if which=='full' else ROOT/'outer/links'
        if which!='full' and area!='outer':continue
        for f in sorted(folder.glob('???/seeds.csv.gz')):
            if (ROOT/'halt').exists() or (cross/'stop').exists():raise SystemExit
            i=int(f.parent.name)
            key=f'{area}-{i:03d}'
            if key not in files:continue
            table,field=files[key]
            a=pd.read_csv(f)
            if which!='full':
                a=a[(a.rms2<.155)&(a.r>35)].copy()
                if not len(a):continue
                d=sample(pd.read_csv(table),ex)
            else:d=source('' if area=='fields' else area,i,ex)[0]
            ids=np.array([u.split() for u in a.ids])
            index=d.set_index('id')
            v=index.loc[ids.ravel()].V.to_numpy().reshape(-1,4)
            space=a[cols].to_numpy()
            keep=(np.sum(space[:,3:]**2,axis=1)<2*SYSTEM/norm(space[:,:3]))&(np.ptp(v,axis=1)<1.24)
            a=a[keep].copy()
            if not len(a):continue
            a['V0']=np.median(v[keep],axis=1)
            a['field']=key
            a['lon'],a['lat'],a['radius']=field
            results.append(a)
            observations.append(d[d.id.isin(ids[keep].ravel())][['id','ra','dec','mjd','V','filter','expnum']])
            print('seed',key,len(a),flush=True)
    b=pd.concat(results,ignore_index=True).drop_duplicates('ids').reset_index(drop=True)
    x=pd.concat(observations,ignore_index=True).drop_duplicates('id').reset_index(drop=True)
    b[keys]=x.reset_index().set_index('id').loc[' '.join(b.ids).split()]['index'].values.reshape(-1,4)
    x.to_csv(pos,index=False)
    b.to_csv(ref,index=False)
    return b,x

def evaluate(key,field,d,b,x,fn,folder,onlynew=True):
    w=folder/key
    w.mkdir(exist_ok=True)
    near=AS*norm(vec(b.lon,b.lat)-vec(*field[:2]))/3600.
    y=b[(b.field!=key)&(near<13.)].copy()
    if not len(y) or not len(d):return
    print('target',key,'n',len(d),'states',len(y),flush=True)
    sets=[]
    total=np.zeros(3,dtype='i8')
    for start in range(0,len(y),2500):
        sel=y.iloc[start:start+2500]
        h,stat=match(fn,d,sel,field,w,window=3500.,station=site,seeds=x)
        total+=stat
        if not len(h):continue
        h=h[h.sep<1.27].copy()
        if not len(h):continue
        u=d.iloc[h.member]
        t=sel.iloc[h.trial]
        h['src']=t.index.to_numpy()
        h['old']=t.field.values
        h['mjd']=u.mjd.values
        h['V']=u.V.to_numpy()
        h['ra']=u.ra.values
        h['dec']=u.dec.values
        h['expnum']=u.expnum.values
        h['dv']=abs(u.V.values-t.V0.values)
        h['outside']=AS*norm(vec(t.lon,t.lat)-vec(u.ra,u.dec))/3600.-t.radius.values
        if onlynew:h=h[h.outside>.012]
        if len(h):sets.append(h)
    counts=[0]*9
    if sets:
        a=pd.concat(sets,ignore_index=True)
        a.to_csv(w/'hits.csv',index=False)
        counts=a[a.dv<.95].groupby('control').size().reindex(range(9),fill_value=0).tolist()
    print('hits',key,counts,total.tolist(),flush=True)
    (w/'done.json').write_text(json.dumps(dict(n=len(d),predictions=total.tolist(),hits=counts)))
def run(which):
    ex=all_visits()
    b,x=paths(ex,which)
    folder=cross/which
    fn=predict(folder)
    for key,p,field in pointings():
        if (ROOT/'halt').exists() or (cross/'stop').exists():return
        if (folder/key/'done.json').exists():continue
        if min(AS*norm(vec(b.lon,b.lat)-vec(*field[:2]))/3600.)>13.:continue
        raw=pd.read_csv(p)
        d=sample(raw,ex) if "gmag" in raw.columns else prepare(raw[raw.ndet==1],ex,wide=True).dropna(subset=["V"])
        evaluate(key,field,d,b,x,fn,folder)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--which',choices=['full','edge'],default='full')
    run(p.parse_args().which)
