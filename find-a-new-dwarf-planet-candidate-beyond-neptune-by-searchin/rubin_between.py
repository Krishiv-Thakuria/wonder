"""Find three-night paths without demanding significant motion in a visit."""
from rubin_six import *
from arc_nodes import Arc
import json

def trial(tile,mode='normal',minspan=2,maxspan=7):
    w,d,b=prep(tile,mode)
    a=Arc(d.assign(mjd=d.utc),'X05',list(cones())[tile][:2])
    f=w/f'triples-{minspan}-{maxspan}'
    stop=lambda:(ROOT/'halt').exists() or (area/'stop').exists()
    arrays=[]
    for vals in a.triples(minspan,maxspan,lo=31.,hi=460.,rad=.55,stop=stop):
        arrays.append(np.column_stack(vals))
        if a.count[3]>450000:raise ValueError('narrow tile')
    if stop():return
    z=np.concatenate(arrays) if arrays else np.empty((0,5))
    np.savez_compressed(f,rows=z,ids=d.measurement_id.values)
    info=dict(tile=tile,mode=mode,minspan=minspan,maxspan=maxspan,nodes=len(d),n=len(b),counts=a.count.tolist())
    f.with_suffix('.json').write_text(json.dumps(info))
    print('summary',info,flush=True)
    return z

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',type=int,nargs='*')
    p.add_argument('--mode',default='normal')
    p.add_argument('--minspan',type=int,default=2)
    p.add_argument('--maxspan',type=int,default=7)
    a=p.parse_args()
    for k in a.tiles or range(9):
        if (ROOT/'halt').exists() or (area/'stop').exists():break
        trial(k,a.mode,a.minspan,a.maxspan)
