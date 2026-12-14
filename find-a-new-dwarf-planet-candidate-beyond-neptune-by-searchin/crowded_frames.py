"""Target unused exposures at predictions fixed by a short-arc solution."""
from pathlib import Path
import argparse,time
import pandas as pd,numpy as np
from legacy import request,score,frames
from crowded_confirmation import filters,out,ROOT,cosmos
from sky import DATA

def select(key):
    folder=cosmos if key.startswith('056-') else out
    d=pd.read_csv(folder/'predictions'/(key+'.csv.gz'))
    d=d[(d.sigma<.36)&(d.sep<.85)&(d['filter'].isin(list('griz')))&(d.margin>0)].copy()
    d['rank']=d.margin-d.sigma*1.7-.6*d.fwhm
    d=d.sort_values('rank',ascending=False)
    return d.loc[~d.mid.astype(int).duplicated()].copy()


def query(key,n):
    folder=cosmos if key.startswith('056-') else out
    d=select(key)
    print('target',key,'useful dates',len(d),'selected',min(n,len(d)),flush=True)
    d.head(n).to_csv(folder/(key+'-plan.csv'),index=False)
    z=[]
    for r in d.head(n).itertuples():
        if (ROOT/'halt').exists():break
        if sum(p.stat().st_size for p in (DATA/'legacy').glob('crowd*.tgz'))>290000000:
            print('stopping on storage',flush=True)
            break
        try:
            a=request('crowd-'+key+'-'+str(r.expnum),r.ra0,r.dec0,size=84)
            print('file',r.expnum,a.stat().st_size,flush=True)
            usable=False
            for frame in frames(a):
                header=frame[0]
                if int(header['expnum'])!=r.expnum:continue
                m=score(frame,[r.ra0,r.dec0])
                if not m:continue
                assert abs(m['mjd']-r.mid)*86400<1.
                limit=m['cal']-2.5*np.log10(5*m['err'])
                record=dict(key=key,ra0=r.ra0,dec0=r.dec0,uncertainty=r.sigma,limit=limit,
                    estimated_mag=r.v-filters[r.filter],**m)
                print('tested',r.expnum,r.filter,'signal',round(m['sn'],3),'limit',round(limit,3),
                      'prediction',round(record['estimated_mag'],3),'sigma',round(r.sigma,3),flush=True)
                z.append(record)
                usable=True
            if not usable:print('no matching exposure',r.expnum,flush=True)
            if z:pd.DataFrame(z).to_csv(folder/(key+'-photos.csv'),index=False)
        except Exception as exc:
            print('failed',r.expnum,repr(exc)[:95],flush=True)
            time.sleep(21)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--path',default='6a64f6d82c6b5c')
    p.add_argument('--limit',type=int,default=4)
    a=p.parse_args()
    query(a.path,a.limit)
