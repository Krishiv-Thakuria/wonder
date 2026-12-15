"""Link separated Rubin observing windows on opposite sides of opposition."""
from rubin_consensus import *
from sky import dot,SYSTEM
from season_fifth import negative
from pathlib import Path
import subprocess,ctypes as ct


def compile_pass():
    path=stream/'opposition.so'
    subprocess.run(['c++','-O3','-DOPPOSITION_PASS','-std=c++17','-shared','-fPIC','fink_triplets.cpp','-o',path],check=True)
    f=ct.CDLL(str(path.resolve())).triplets
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]
    f.restype=ct.c_int
    return f


def seeds(i,f):
    w=stream/f'{i:03d}'
    if not (w/'sample.json').exists():raise ValueError('finish the field download first')
    d=select(raw(i))
    d['mjd']=d.utc
    x=coord(d,centers_at(i))
    for k,y in d.groupby(d.utc.astype(int)):print('date',k,len(y),y.visit.nunique(),flush=True)
    zfile=w/'opposition.csv.gz'
    if zfile.exists():return d,x,pd.read_csv(zfile)
    if len(d)>33000:raise ValueError('dense')
    work=w/'optmp.csv'
    a=np.zeros(3,dtype='i8')
    t0=time.monotonic()
    rc=f(x.ctypes.data,len(x),str(work).encode(),a.ctypes.data)
    if rc!=0:raise ValueError('triplet overflow')
    t=pd.read_csv(work)
    work.unlink()
    print('tested',i,a.tolist(),round(time.monotonic()-t0,3),flush=True)
    from survey_api import write
    write(zfile,t.to_csv(index=False).encode())
    (w/'op-seed.json').write_text(json.dumps(a.tolist()))
    return d,x,t


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='+',type=int)
    f=compile_pass()
    for i in p.parse_args().tiles:seeds(i,f)
