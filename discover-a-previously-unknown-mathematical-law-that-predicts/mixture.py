"""Moment-calibrated spatial mixture. Only a prefix of the animal is used."""
import argparse
import io
import json
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd
import external_fetch as zen
import fine_fetch
from external import records
from tracks import Track,series,displacement,unit,dot,clip
from design import features
from predictors import predict

def fine_tracks(key):
    if zen.md5(zen.file(key))!=zen.FILES[key][2]:
        raise ValueError('Wrong source checksum')
    if key=='boar':
        df=pd.read_csv(zen.file(key))
        for i,(_,d) in enumerate(df.groupby('NAME')):
            d=d.copy()
            d['t']=pd.to_datetime(d.timestamp,format='%d/%m/%Y %H:%M',utc=True)
            d=d.sort_values('t').drop_duplicates('t')
            t=d.t.dt.as_unit('us').astype('int64').values/1e6
            meta=dict(id=key,cluster=key,species='Sus scrofa',group='fine')
            yield Track(meta,i,t,np.deg2rad(d[['LONGITUDE','LATITUDE']].to_numpy())),i
    elif key=='pigeons':
        ids={}
        with zipfile.ZipFile(zen.file(key)) as archive:
            for i,f in enumerate(archive.infolist()):
                if not f.filename.endswith('.csv') or '__MACOSX' in f.filename:
                    continue
                name=Path(f.filename).stem
                who=re.match(r'^[A-Za-z]\d+',name)
                if not who or f.file_size>10_000_000:
                    raise ValueError(f.filename)
                bird=ids.setdefault(who.group(),len(ids))
                df=pd.read_csv(io.BytesIO(archive.read(f)),skipinitialspace=True)
                df['t']=pd.to_datetime(df.Date+' '+df.Time,format='mixed',utc=True,errors='coerce')
                d=df.dropna(subset=['t','Latitude','Longitude']).sort_values('t').drop_duplicates('t')
                if len(d)<90:
                    continue
                t=d.t.dt.as_unit('us').astype('int64').values/1e6
                xy=np.deg2rad(d[['Longitude','Latitude']].to_numpy())
                meta=dict(id=key,cluster=key,species='Columba livia',group='fine')
                yield Track(meta,i,t,xy),bird

def sites(tr,i,dt,scale):
    t,x=tr.time,tr.xy
    left=np.searchsorted(t,t[i]-256.25*dt)
    right=np.searchsorted(t,t[i]-1.75*dt,side='right')
    out=np.zeros((len(i),2),complex)
    for a in range(0,len(i),256):
        b=slice(a,a+256)
        n=right[b]-left[b]
        offsets=np.arange(n.max())
        valid=offsets<n[:,None]
        j=np.where(valid,left[b,None]+offsets,0)
        v=displacement(x[i[b],None],x[j])
        g=unit(v)*valid
        w=1/(1+np.sqrt(abs(v)/(4*scale)))
        out[b,0]=(g*w).sum(axis=1)/np.maximum(1.e-12,(w*valid).sum(axis=1))
        out[b,1]=g.sum(axis=1)/np.maximum(1,n)
    return out

def evaluate(tr,bird,model):
    d=features(tr,hmm=True)
    if d is None:
        return
    x,t=tr.xy,tr.time
    dt=tr.cadence()
    cut=len(t)//3
    orig=np.arange(cut)
    prev=tr.nearest(t[orig]-dt)
    nxt=tr.nearest(t[orig]+dt)
    good=(abs(t[orig]-t[prev]-dt)<=.2*dt)&(abs(t[nxt]-t[orig]-dt)<=.2*dt)&(nxt<cut)
    u=-unit(displacement(x[orig],x[prev]))
    good&=abs(u)>0
    if good.sum()<20:
        return
    orig,u,nxt=orig[good],u[good],nxt[good]
    m=dot(u,unit(displacement(x[orig],x[nxt]))).mean()
    s=d.scale.iloc[0]
    F=sites(tr,np.r_[orig,d.i.to_numpy()],dt,s)
    q=dot(u[:,None],F[:len(orig)]).mean(axis=0)
    p=np.clip((m-q)/np.maximum(1.e-10,1-q),0.,1.)
    F=F[len(orig):]
    speed=d.step.to_numpy()/s
    pstar=np.divide(speed*p[0],speed*p[0]+1-p[0],out=np.ones(len(d)),where=(speed*p[0]+1-p[0])>0)
    P=predict(d,model,clock=False)
    P['static']=p[0]*d.u.values+(1-p[0])*F[:,0]
    P['uniform']=p[1]*d.u.values+(1-p[1])*F[:,1]
    P['speed_mix']=pstar*d.u.values+(1-pstar)*F[:,0]
    P['sites']=F[:,0]
    row=dict(study=tr.meta['id'],species=tr.meta['species'],animal=bird,track=tr.animal,n=len(d),
             hours=dt/3600,m=m,q=q[0],p=p[0])
    for name in ['sites','crw','hmm','field','local','strong','stack','uniform','static','speed_mix']:
        row[name]=np.mean(abs(d.y.values-P[name])**2)
    return row

def run(key):
    model=json.loads(Path('coefficients.json').read_text())
    if key in ('boar','pigeons'):
        source=fine_tracks(key)
    elif key in ('test','reserve','dev'):
        source=((t,t.animal) for t in series(key))
    else:
        source=((t,t.animal) for t in records(key))
    rows=[]
    for j,(tr,who) in enumerate(source):
        r=evaluate(tr,who,model)
        if r is not None:
            rows.append(r)
        if j%100==0:
            print(key,j,len(rows),'eligible',flush=True)
    df=pd.DataFrame(rows)
    Path('results').mkdir(exist_ok=True)
    if df.empty:
        print('No eligible cases',key)
        return
    df.to_csv(f'results/{key}_mixture.csv',index=False,float_format='%.10g')
    a=df.groupby(['study','species','animal']).mean()
    print(key,len(a),len(df),df.n.sum(),a[['crw','hmm','local','field','uniform','static','speed_mix']].mean().round(6).to_dict(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('sources',nargs='+')
    for key in p.parse_args().sources:
        run(key)
