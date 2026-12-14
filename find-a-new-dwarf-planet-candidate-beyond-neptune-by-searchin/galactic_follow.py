"""Test the plane path on additional nights including objects with repeated visits."""
import argparse,time
import pandas as pd,numpy as np
from galactic_case import folder,model,predict,ROOT
from sky import norm,vec,AS
from survey_api import nsc,write
from season_identify import hits,lookup


def survey(d,f):
    p=folder/'plane70-predictions.csv'
    a=pd.read_csv(p) if p.exists() else predict(d,f)
    a=a[(a.sigma<1.5)&(a.sep<1.0)].copy()
    a['night']=a.mid.astype(int)
    entries=[]
    for day,g in a.groupby('night'):
        radius=(max(AS*norm(vec(g.ra0,g.dec0)-vec(g.ra0.mean(),g.dec0.mean())))+8.)/3600.
        entries.append((day,g.ra0.mean(),g.dec0.mean(),radius))
    print('predictions',len(a),'dates',len(entries),flush=True)
    rows=[]
    for i in range(0,len(entries),10):
        group=entries[i:i+10]
        dst=folder/f'other-{i:03d}.csv.gz'
        if not dst.exists():
            where=' or '.join(f'q3c_radial_query(ra,dec,{x:.8f},{y:.8f},{r:.8f})' for k,x,y,r in group)
            sql='select id,ra,dec,mjd,deltamjd,ndet,flags,least(gmag,rmag,imag,zmag,vrmag) as mag from nsc_dr2.object where deltamjd<0.5 and ('+where+')'
            raw=nsc(sql,timeout=140)
            if not raw.startswith(b'id,ra,dec,mjd,'):raise ValueError('bad query response')
            write(dst,raw)
            time.sleep(8)
        b=pd.read_csv(dst)
        for k,x,y,r in group:
            z=b[abs(b.mjd-k-.5)<.65].copy()
            if not len(z):continue
            m=z.mjd.values
            pos=f.predict(m,'W84')[0]
            z['sep']=AS*norm(vec(z.ra,z.dec)-vec(*pos.T))
            z['day']=k
            rows.append(z)
    if rows:
        w=pd.concat(rows).sort_values('sep').drop_duplicates('id')
        print('nearby',len(w),'inside 1.5',sum(w.sep<1.5))
        print(w.head(5).round(5).to_string(index=False))
        w.to_csv(folder/'plane70-others.csv',index=False)
    else:print('no additional same-date detections')


def identify(d):
    site=ROOT/'skybot'
    site.mkdir(exist_ok=True,parents=True)
    for r in d.sort_values('V').itertuples():
        if (ROOT/'halt').exists():break
        if (site/(r.id+'.txt')).exists():continue
        try:
            v=lookup(r,site)
            print(r.id,'reply',len(v),'bytes',hits(d,site),flush=True)
        except Exception as e:print(type(e).__name__,r.id,flush=True)
        time.sleep(15)
    print('final',hits(d,site),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--skybot',action='store_true')
    a=p.parse_args()
    folder.mkdir(exist_ok=True,parents=True)
    d,f=model(True)
    if a.skybot:identify(d)
    else:survey(d,f)
