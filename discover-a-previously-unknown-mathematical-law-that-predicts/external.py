"""Apply the unchanged MoveBench models to independently processed public tables."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from external_fetch import file,md5,FILES
from tracks import Track
from design import features
from predictors import predict
from evaluate import summarize

def parse(key):
    path=file(key)
    if md5(path)!=FILES[key][2]:
        raise ValueError(f'{key}: incorrect data version')
    if key=='buffalo':
        d=pd.read_excel(path)
        # Deployment around Lake Chimaditida. Exclude fixes outside the region.
        d=d[d.lat.between(39,42)&d.lng.between(20,24)].copy()
        d['species']='Water buffalo'
        return d,'id_collar','time_stamp','lng','lat'
    d=pd.read_csv(path,low_memory=False)
    if key=='gulls':
        d['species']='Caspian gull'
        return d,'device_info_serial','date_time','longitude','latitude'
    if key=='raptors':
        d['t']=pd.to_datetime(d.t,format='%d.%m.%Y %H:%M',errors='coerce')
        return d,'id','t','x','y'
    if key=='fulmar':
        d['species']='Northern fulmar'
        d['Date']=pd.to_datetime(d.Date,format='%d/%m/%Y %H:%M',errors='coerce')
        return d,'birdID','Date','Longitude','Latitude'
    if key=='cattle':
        d['species']='Cattle'
        return d,'id_collar','time_stamp','lng','lat'
    if key=='carnivores':
        d['species']=d['individual.taxon.canonical.name']
        d['series']=d['study.id'].astype(str)+'/'+d['individual.local.identifier'].astype(str)
        d=d.loc[d['location.lat'].abs().le(90)&d['location.long'].abs().le(180)].copy()
        return d,'series','timestamp','location.long','location.lat'
    raise ValueError(key)

def records(key):
    d,who,when,lon,lat=parse(key)
    d[when]=pd.to_datetime(d[when],format='mixed',utc=True,errors='coerce')
    d=d.dropna(subset=[when,lon,lat,who,'species'])
    for i,((sp,_),s) in enumerate(d.groupby(['species',who],sort=True)):
        s=s.sort_values(when,kind='stable').drop_duplicates(when)
        if len(s)<90:
            continue
        xy=np.deg2rad(s[[lon,lat]].values.astype(float))
        t=s[when].dt.as_unit('us').astype('int64').values/1.e6
        meta=dict(id=key,cluster=key,species=sp,group='external')
        yield Track(meta,i,t,xy)

def run(key):
    model=json.loads(Path('coefficients.json').read_text())
    rows=[]
    for tr in records(key):
        for scenario,stride,gap in [('main',1,0),('double',2,0),('gap',1,1)]:
            d=features(tr,stride=stride,gap=gap,extra=scenario=='main',hmm=True)
            if d is None:
                continue
            preds=predict(d,model,clock=scenario=='main',gap=gap)
            rows.append(summarize(d,preds,scenario))
            if scenario=='main':
                mask=(d.small.to_numpy()>100)&(d.nextstep.to_numpy()>100)
                if mask.any():
                    rows.append(summarize(d,preds,'long',mask))
    if not rows:
        print('No qualifying tracks for',key)
        return
    frame=pd.DataFrame(rows)
    Path('results').mkdir(exist_ok=True)
    frame.to_csv(f'results/external_{key}.csv',index=False,float_format='%.10g')
    main=frame.query("scenario=='main'")
    print(key,len(main),main.n.sum(),flush=True)
    print(main.groupby('species')[['hours','local','field','hmm','strong','stack','all']].mean().round(5),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+',choices=list(FILES))
    for k in p.parse_args().keys:
        run(k)
