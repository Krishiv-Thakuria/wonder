"""Predict separate visits for orbits from the two DECam plus two Rubin test."""
from exchange import (folder,ROOT,cones,fresh,match,predictor,keys,cols,southern_fields,
                      vec,AS,norm,np,pd,time,json,detections,argparse)
from orbit import Fit
from sky import elements
from ztf_sparse import seasons

dest=folder/'extra'


def full(d,r):
    x=d.sort_values('mjd')
    t=x.mjd.values
    def solve(u,state):
        return Fit(u.mjd.values,u.station.values.astype('S3'),u.ra.values,u.dec.values,
                   np.where(u.station.values=='X05',.15,.20),epoch=r.epoch,
                   limits=(t.min()-1,t.max()+1)).solve(state)
    f=solve(x,r[cols].values.astype(float))
    e=elements(f.state)
    a=dict(span=np.ptp(t),seasons=len(np.unique(seasons(t,x.ra.iloc[0]))),
           rms=f.rms,maximum=max(norm(f.res)),H=np.median(x.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs))),
           spread=np.ptp(x.V),**e)
    if f.rms<.35 and e['a']>0 and e['q']>8:
        misses=[]
        for y in x.itertuples():
            g=solve(x[abs(x.mjd-y.mjd)>.5],f.state)
            p=g.predict(np.array([y.mjd]),y.station)[0][0]
            misses.append(AS*norm(vec(*p)-vec(y.ra,y.dec)))
        a.update(hold=max(misses),epoch=f.epoch,**dict(zip(cols,f.state)))
    return a


def one(i,p,f):
    w=dest/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    a=pd.read_csv(p/'fits.csv.gz')
    d=pd.read_csv(p/'data.csv.gz')
    center=cones()[i]
    d['station']=np.where(d.tile=='rubin','X05','W84')
    assert all(' '.join(x)==y for x,y in zip(d.id.to_numpy()[a[keys].values],a.ids))
    x=fresh(i,25.7)
    out=[];fits=[];positions=[]
    targets=[('rubin',(*center,.5 if i==1 else 1.2),None)]
    targets.extend((tag,c,v) for tag,c,v in southern_fields() if norm(vec(*center)-vec(*c[:2]))*AS<10*3600)
    for tag,c,v in targets:
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        s='X05' if tag=='rubin' else 'W84'
        y=x if v is None else detections(v)
        if not len(y):continue
        stats=dict(tile=i,survey=tag,seeds=len(a),rows=len(y),trials=0,inside=0,hits=[0]*9)
        count=np.zeros(9,dtype=int)
        for j in range(0,len(a),8000):
            b=a.iloc[j:j+8000]
            h,n=match(f,y,b,c,w,window=4400.,station=s,seeds=d)
            stats['trials']+=int(n[0])
            stats['inside']+=int(n[1])
            if not len(h):continue
            mag=d.V.to_numpy()[b[keys].values[h.trial]]
            h=h[(h.sep<2.5)&(abs(y.V.values[h.member]-np.median(mag,axis=1))<1.35)]
            count+=h.groupby('control').size().reindex(range(9),fill_value=0).to_numpy(dtype=int)
            for hit in h[h.control==0].itertuples():
                r=b.iloc[hit.trial]
                columns=['id','mjd','ra','dec','station','V']
                t=pd.concat([d.iloc[r[keys].values.astype(int)][columns],y.iloc[[hit.member]].assign(station=s)[columns]],ignore_index=True)
                if t.id.nunique()!=5:continue
                try:fit=full(t,r)
                except (ValueError,OverflowError,np.linalg.LinAlgError) as e:fit=dict(error=str(e)[:80])
                fits.append(dict(trial=hit.trial+j,source=tag,sep=hit.sep,extra=hit.id,ids=r.ids,**fit))
                positions.append(t)
        stats['hits']=count.tolist()
        out.append(stats)
    if fits:
        g=pd.DataFrame(fits)
        g.to_csv(w/'fits.csv',index=False)
        pd.concat(positions).drop_duplicates('id').to_csv(w/'positions.csv',index=False)
        print('hits',i,g[[k for k in ['trial','sep','rms','q','r','H','hold','seasons'] if k in g]].round(3).head(6).to_string(index=False),flush=True)
    t=w/'stats.tmp'
    t.write_text(json.dumps(out))
    t.replace(w/'stats.json')
    print('done',i,len(a),sum(r['inside'] for r in out),np.sum([r['hits'] for r in out],axis=0),flush=True)


def run(minutes):
    f=predictor(dest)
    end=time.monotonic()+minutes*60
    while True:
        for z in sorted(folder.glob('[0-9]*/stats.json')):
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            if (dest/z.parent.name/'stats.json').exists() or not (z.parent/'fits.csv.gz').exists():continue
            one(int(z.parent.name),z.parent,f)
        if time.monotonic()>=end:return
        time.sleep(50)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
