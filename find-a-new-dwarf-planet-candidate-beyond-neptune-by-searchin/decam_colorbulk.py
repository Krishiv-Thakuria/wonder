"""Recover the individual measurements of groups spanning several minutes in multiple bands."""
from decam_colortest import *
import hashlib
def ids(i):
    w=work/f'{i:03d}'
    d=pd.read_csv(w/'positions.csv.gz')
    y=d[d.broad&(d.span>.0045)&(d.V<23.75)].copy()
    y['quality']=y.V+3*y.err+.6*y.width+.23*(y['flags']>0)
    return y.sort_values(['quality','id'])
def fetch(fields,n):
    fails=0
    for k in range(n):
        for i in fields:
            if (ROOT/'halt').exists() or (work/'stop').exists() or (work/'bulk-stop').exists():return
            folder=work/f'{i:03d}'
            if not (folder/'positions.csv.gz').exists():continue
            b=ids(i).iloc[k*156:(k+1)*156]
            if not len(b):continue
            key=hashlib.sha256(' '.join(b.id).encode()).hexdigest()[:8]
            w=folder/f'exact-{k}-{key}'
            w.mkdir(exist_ok=True)
            if (w/'measure.csv.gz').exists():continue
            print(i,k,len(b),'groups',flush=True)
            z=measure(b,w)
            if z is None:
                fails+=1
                if fails>=2:return
                time.sleep(195)
                continue
            fails=0
            print('unique',z.objectid.nunique(),'missing',len(set(b.id)-set(z.objectid)),flush=True)
            time.sleep(102)
def load(i,ex):
    w=work/f'{i:03d}'
    tables=[pd.read_csv(f) for f in sorted(w.glob('exact-*/measure.csv.gz'))]
    if not tables:return
    b=pd.concat(tables,ignore_index=True).drop_duplicates('measid')
    d=ids(i)
    b=b[b.objectid.isin(d.id)]
    a=timed(b,ex)
    z=d[d.id.isin(a.objectid)]
    return z,a
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',type=int,nargs='+')
    p.add_argument('--batches',type=int,default=7)
    args=p.parse_args()
    fetch(args.ids,args.batches)
