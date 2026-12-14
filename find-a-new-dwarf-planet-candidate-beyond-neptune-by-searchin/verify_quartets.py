"""Compare the batched energy profiles and blocked enumeration to the original code."""
import argparse, tempfile
import pandas as pd,numpy as np
from pathlib import Path
from survey_chunks import match,compile_range,join
from quartet_profile import build,compare,INDEX,ROOT
from survey_match import coordinates, run
from survey_download import fields
import ctypes as ct

sample=Path('measurements/quad-sample.csv')


def freeze():
    out=[]
    for band in ['gri','z']:
        d=pd.read_csv(ROOT/'dense'/(band+'-sources.csv.gz'))
        s=pd.read_csv(ROOT/'dense'/(band+'.csv')).sample(120,random_state=19)
        a=d.iloc[s[INDEX].values.ravel()][['id','mjd','ra','dec','V','mag']].copy()
        a['bandset']=band
        a['seed']=np.repeat(s.index,4)
        out.append(a)
    pd.concat(out).to_csv(sample,index=False)


def check(tmp):
    f=build(tmp/'grid.so')
    g=compile_range(tmp/'range.so')
    full=ct.CDLL(str((tmp/'range.so').resolve())).quad
    full.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    full.restype=ct.c_int
    a=pd.read_csv(sample)
    for b,d in a.groupby('bandset'):
        s=pd.DataFrame(np.arange(len(d)).reshape(-1,4),columns=INDEX)
        assert (d.groupby('seed').size()==4).all()
        print('passband group',b,flush=True)
        compare(f,d,s)
    d=a.drop_duplicates('id').reset_index(drop=True)
    center=dict(fields())[4][:2]
    expected=tmp/'full.csv'
    ordered,reference=run(full,d,center,expected)
    p=coordinates(ordered,center)
    # Deliberately cut some visits into pieces. Exactly one block must
    # process the entire visit, regardless of how the rows straddle it.
    for step in [1,13,49]:
        cuts=range(0,len(d),step)
        files=[tmp/f'{i:05d}.csv' for i in cuts]
        count=np.sum([match(g,p,path,i,i+step) for path,i in zip(files,cuts)],axis=0)
        dest=tmp/'combined.csv'
        join(files,dest)
        assert reference[-1]>0 and np.array_equal(count,reference)
        assert dest.read_bytes()==expected.read_bytes()
        print('same rows and counters',len(d),'step',step,count.tolist(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    ROOT.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:check(Path(tmp))
