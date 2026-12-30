"""Read public Breakthrough Listen tables without unpacking multi-GB JSON to disk."""
from pathlib import Path
import argparse, gzip, hashlib
import numpy as np
import pandas as pd
from common import fetch, C, O
try:
    from orjson import loads
except ImportError:
    from json import loads

CACHE=C/'radio'
OUT=O/'radio'
FIG=Path('findings/radio')
for p in (CACHE,OUT,FIG):p.mkdir(exist_ok=True,parents=True)
ROOT='https://bldata.berkeley.edu/ATLAS/MeerKAT/'
MONTHS=('2025_11_dups','2025_11','2025_12')


def records(path):
    # These archives are flat lists of objects with scalar values.
    with gzip.open(path,'rb') as f:
        assert f.read(1)==b'['
        carry=b''
        while part:=f.read(4*1024**2):
            buf=carry+part
            k=buf.rfind(b'},{')
            if k<0:
                carry=buf
                continue
            yield loads(b'['+buf[:k+1]+b']')
            carry=buf[k+2:]
        yield loads(b'['+carry)


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def convert(key):
    dst=OUT/(key+'.npz')
    if dst.exists():return
    assert key in MONTHS or key=='undated'
    name='atlas_hits.json.gz' if key=='undated' else 'atlas_hits_'+key+'.json.gz'
    path=fetch(CACHE/name,ROOT+name,interval=2)
    groups={}
    batches=[]
    cols=['frequency','driftRate','snr','tstart','beam','driftSteps']
    meta=['tstart','sourceName','ra','dec','numTimesteps','tsamp','foff','beam','telescopeId']
    for rows in records(path):
        frame=pd.DataFrame.from_records(rows,columns=cols+meta[1:7]+['telescopeId'])
        for v in frame[meta].drop_duplicates().itertuples(index=False,name=None):
            groups[v]=groups.get(v,0)+1
        # frequency is the recorded frequency of the first bin in the track.
        batches.append(tuple(frame[k].to_numpy().astype(t) for k,t in zip(cols,['f8','f8','f4','f8','i4','i4'])))
    values={k:np.concatenate(v) for k,v in zip(cols,zip(*batches))}
    metadata=pd.DataFrame(list(groups),columns=meta)
    metadata.to_csv(OUT/(key+'.csv'),index=False)
    np.savez(dst,**values)
    print(key,digest(path),len(values['snr']),metadata.nunique().to_dict(),flush=True)
    for k,v in values.items(): print(k,np.min(v),np.max(v))
    print(metadata.groupby('sourceName').agg({'beam':'nunique','tstart':'nunique'}).head(10))
    print(metadata.head(5).to_string(index=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('datasets',nargs='*')
    for key in ap.parse_args().datasets or MONTHS[1:]:convert(key)
