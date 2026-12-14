"""Restore the central coincidences one at a time and together, then refit."""
from pathlib import Path
import argparse,gzip
import pandas as pd,numpy as np
from io import StringIO
from dense_validation import out,dest,holdout
from crowded_confirmation import cols,filters
from survey_fields import exposures


def extract(band,w):
    ids=set(' '.join(w.matches.fillna('')+' '+w.ids).split())
    with gzip.open(dest/'0028.csv.gz','rt') as f:
        header=f.readline()
        x=pd.read_csv(StringIO(header+''.join(line for line in f if line.split(',',1)[0] in ids)))
    assert len(x)==len(ids)
    e=exposures().sort_values('mjd').reset_index(drop=True)
    t=e.mjd.values
    j=np.searchsorted(t,x.mjd)
    l=np.maximum(0,j-1)
    j=np.minimum(len(t)-1,j)
    j=np.where(abs(t[j]-x.mjd)<abs(t[l]-x.mjd),j,l)
    assert max(abs(t[j]-x.mjd))<.000005
    exp=e.iloc[j].reset_index(drop=True)
    x['mjd']=exp.mjd+exp.exptime/172800
    x['filter']=exp['filter']
    x['expnum']=exp.expnum
    x['V']=x.mag+x['filter'].map(filters)
    x=x[['id','mjd','ra','dec','expnum','mag','filter','V','flags','err']]
    x.to_csv(out/(band+'-six.csv'),index=False)
    return x


def run(band,live):
    p=out/(band+'-audit.csv') if live else Path('measurements/crowded-'+band+'.csv')
    a=pd.read_csv(p)
    w=a[(a.count0>0)&~(a.catalogMax<1)]
    x=extract(band,w) if live else pd.read_csv('measurements/'+band+'-six.csv')
    x=x.set_index('id')
    rows=[]
    for r in w.itertuples():
        st=np.array([getattr(r,key) for key in cols])
        extra=r.matches.split()
        for addition in [[z] for z in extra]+([extra] if len(extra)>1 else []):
            ids=r.ids.split()+addition
            d=x.loc[ids].sort_values('mjd')
            z=holdout(d,r.epoch,st)
            rows.append(dict(path=r.path,ids=' '.join(ids),n=len(ids),added=' '.join(addition),
                             span=np.ptp(d.mjd),**z))
    d=pd.DataFrame(rows)
    out.mkdir(parents=True,exist_ok=True)
    d.to_csv(out/(band+'-refit.csv'),index=False)
    good=d[d.hold<1] if 'hold' in d else d.iloc[:0]
    print('paths',len(w),'trials',len(d),'bound',sum(d.a>0),'rms <= .25',sum(d.rms<=.25),'passed',len(good))
    print(d.sort_values('rms')[[k for k in ['path','n','added','r','q','H','rms','hold'] if k in d]].head(8).round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--band',default='gri',choices=['gri','z'])
    a=p.parse_args()
    run(a.band,a.live)
