"""Look inside observing windows that did not supply a long opposition interval."""
from rubin_stream import stream,centers,raw
import rubin_dec_link as linker
from rubin_dec_sky import base,ROOT,time,json,argparse
out=base/'within'
def points():
    for x,y,t,r in centers():yield x,y,r
def read(i):
    if not (stream/f'{i:03d}'/'sample.json').exists():raise ValueError('field missing')
    d=raw(i)
    if not len(d):return d
    return d[(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
def run(start,stop):
    out.mkdir(exist_ok=True)
    lib=[linker.build(bool(p),out) for p in range(2)]
    for i in range(start,stop):
        p=stream/f'{i:03d}'/'sample.json'
        if not p.exists():continue
        if json.loads(p.read_text())['nights']<3:continue
        for j,f in enumerate(lib):
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            if sum(p.stat().st_size for p in out.rglob('*') if p.is_file())>80e6:return
            flag=out/f'{i:03d}-{j}.done'
            if flag.exists():continue
            print('field',i,j,flush=True)
            t=time.monotonic()
            result=linker.search(i,f,bool(j),out,points,read)
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            flag.write_text(json.dumps(result))
            print('done',i,j,round(time.monotonic()-t,1),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=23)
    p.add_argument('--stop',type=int,default=146)
    a=p.parse_args()
    run(a.start,a.stop)
