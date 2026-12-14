"""Pair-of-pairs search for distant objects across widely separated nights."""
import argparse,ctypes as ct,subprocess,json,time
import pandas as pd,numpy as np
from survey_match import ROOT,coordinates,fields,write


def build():
    path=ROOT/'survey_seasons.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','survey_seasons.cpp','-o',str(path)],check=True)
    fn=ct.CDLL(str(path.resolve())).seasons
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    fn.restype=ct.c_int
    return fn


def search(fn,tile,field):
    folder=ROOT/'seasons'
    folder.mkdir(exist_ok=True)
    key=f'{tile:04d}'
    d=pd.read_csv(ROOT/'pairs'/(key+'.sources.csv.bz2'))
    d=d[d.V<23.8].copy().reset_index(drop=True)
    if not len(d):return
    p=coordinates(d,field[:2])
    assert np.all(np.diff(p[:,0])>=0)
    count=np.zeros(6,dtype='i8')
    file=folder/(key+'.csv')
    start=time.time()
    code=fn(p.ctypes.data,len(p),str(file).encode(),count.ctypes.data,1200.)
    if code:raise ValueError((code,count))
    s=pd.read_csv(file)
    if len(s):
        ix=s[['i','j','k','l']].to_numpy()
        s['span']=np.ptp(d.mjd.to_numpy()[ix],axis=1)
        s['R']=1/s.g
        s['Hrough']=np.median(d.V.to_numpy()[ix],axis=1)-10*np.log10(s.R)
    d.to_csv(folder/(key+'.sources.csv.bz2'),index=False)
    write(file.with_suffix('.csv.gz'),s.to_csv(index=False).encode())
    file.unlink()
    rec=dict(zip(['pairs','allowed','third','passing','fourth','passed'],map(int,count)))
    (folder/(key+'.json')).write_text(json.dumps(dict(tile=tile,records=len(d),**rec)))
    print(tile,len(d),count.tolist(),'sec',round(time.time()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=305)
    p.add_argument('--minutes',type=float,default=0.)
    args=p.parse_args()
    fn=build()
    end=time.time()+args.minutes*60
    while True:
        for tile,field in fields():
            if tile>=args.stop or not (ROOT/'pairs'/f'{tile:04d}.json').exists():continue
            if (ROOT/'seasons'/f'{tile:04d}.json').exists():continue
            if (ROOT/'halt').exists():break
            search(fn,tile,field)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(60)
