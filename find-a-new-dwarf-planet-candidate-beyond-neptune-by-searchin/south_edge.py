"""Edge-pair sparse-season search on independent DECam observations."""
import argparse,json,time
from pathlib import Path
import numpy as np,pandas as pd
from middle_pair import orbit,keys,select,exposures,prepare,ROOT
from survey_match import coordinates
from survey_download import fields
from ztf_sparse import trial,build
from ztf_extra import match,build as predictor,cols
from dense_validation import holdout
from sky import norm

dest=ROOT/'south_edge'


def solve(d,z,center):
    results=[]
    for j in range(0,len(z),2000):
        s=z.iloc[j:j+2000].copy()
        v,t,err=orbit(d,s,center)
        s['epoch']=t
        s['rms2']=err
        s['r']=norm(v[:,:3])
        s[cols]=v
        results.append(s[(s.rms2<.30)&(s.r>53.)])
    return pd.concat(results,ignore_index=True) if results else z.iloc[:0]


def runone(i,field,w,f,g,ex,gap=65.):
    t=time.monotonic()
    origin=field[:2]
    raw=pd.read_csv(ROOT/'fields'/f'{i:04d}.csv.gz')
    d=prepare(raw,ex,wide=True).sort_values(['mjd','ra','id']).reset_index(drop=True)
    d=d.dropna(subset=['V']).reset_index(drop=True)
    x=select(d).copy()
    print('field',i,'wide',len(d),'selected',len(x),flush=True)
    if len(x)>16000:raise RuntimeError('dense')
    w.mkdir(exist_ok=True,parents=True)
    z,n=trial(f,x,origin,w/'part.tmp',gap=gap,span=1800.,minimum=1.4,projection=coordinates)
    stat=dict(tile=i,raw=len(raw),wide=len(d),kept=len(x),pair=n[1],quads=n[5],seasons=len(z),colors=0,
              refined=0,predictions=0,hits=[0]*9,trials=0,passes=0)
    if len(z):
        v=x.V.to_numpy()[z[keys].values]
        s=z[np.ptp(v,axis=1)<=1.35].reset_index(drop=True)
        stat['colors']=len(s)
        a=solve(x,s,origin)
        stat['refined']=len(a)
        if len(a):
            a[keys]=x.index.to_numpy()[a[keys].values]
            a['ids']=[' '.join(ids) for ids in d.id.to_numpy()[a[keys].values]]
            q,c=match(g,d,a,field,w,window=1800.,station='W84')
            stat['predictions']=int(c[1])
            if len(q):follow(d,a,q,w,stat)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stat,default=lambda x:x.item()))
    tmp.replace(w/'stats.json')
    print('result',i,'refined',stat['refined'],'tests',stat['predictions'],'hits',stat['hits'][0],
          'trials',stat['trials'],'passing',stat['passes'],'seconds',round(time.monotonic()-t,2),flush=True)


def follow(d,a,q,w,stat):
    q=q[q.sep<2.5].copy()
    if not len(q):return
    j=q.trial.to_numpy()
    idx=a[keys].to_numpy()[j]
    v=d.V.to_numpy()
    q=q[abs(v[q.member]-np.median(v[idx],axis=1))<=1.35]
    stat['hits']=q.groupby('control').size().reindex(range(9),fill_value=0).tolist()
    if not len(q):return
    q.to_csv(w/'offsets.csv',index=False)
    b=q[q.control==0]
    tests=[]
    seen=set()
    anchors=set()
    for r in b.itertuples():
        seed=a.iloc[r.trial]
        row=sorted(seed[keys].astype(int).tolist()+[r.member])
        names=tuple(sorted(d.id.to_numpy()[row]))
        if names in seen:continue
        seen.add(names)
        trial=d.iloc[row].sort_values('mjd')
        anchors.update(row)
        state=seed[cols].to_numpy(dtype=float)
        base=dict(ids=' '.join(names),seed=seed.ids,extra=r.id,sep=r.sep,span=np.ptp(trial.mjd),
                  dV=np.ptp(trial.V),flags=sum(trial['flags']>0),t0=seed.epoch,
                  **{'initial_'+k:float(x) for k,x in zip(cols,state)})
        try:fit=holdout(trial,seed.epoch,state)
        except (ValueError,np.linalg.LinAlgError) as err:fit=dict(error=str(err)[:90])
        tests.append(dict(**base,**fit))
    if not tests:return
    table=pd.DataFrame(tests)
    table.to_csv(w/'trials.csv',index=False)
    d.iloc[sorted(anchors)][['id','mjd','ra','dec','expnum','filter','mag','err','V','flags']].to_csv(w/'positions.csv',index=False)
    stat['trials']=len(tests)
    stat['passes']=int(sum(table.hold<1)) if 'hold' in table else 0


def run(start,stop):
    f=build(dest)
    g=predictor(dest)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    idx=dict(fields())
    order=sorted(idx,key=lambda i:(i!=103,(ROOT/'fields'/f'{i:04d}.csv.gz').stat().st_size
                 if (ROOT/'fields'/f'{i:04d}.csv.gz').exists() else 0))
    for i in order:
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        if not start<=i<stop or not (ROOT/'fields'/f'{i:04d}.csv.gz').exists():continue
        w=dest/f'{i:03d}'
        if (w/'stats.json').exists():continue
        try:runone(i,idx[i],w,f,g,exp)
        except RuntimeError as e:print('limit',i,str(e)[:110],flush=True)


if __name__=='__main__':
    c=argparse.ArgumentParser()
    c.add_argument('--start',type=int,default=0)
    c.add_argument('--stop',type=int,default=350)
    a=c.parse_args()
    run(a.start,a.stop)
