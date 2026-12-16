"""Reconstruct the first two blocks in each field and replay the motion search offline."""
from decam_colorvotes import *
from pathlib import Path
import tempfile,shutil
dest=Path('measurements')/'chromatic-rates'
def freeze():
    for i in [0,4]:
        w=work/f'{i:03d}'
        p=dest/w.name
        p.mkdir(exist_ok=True,parents=True)
        for k in range(2):
            f,=w.glob(f'exact-{k}-*/measure.csv.gz')
            shutil.copyfile(f,p/f'meas-{k}.csv.gz')
        v=work/('union-4' if i else 'union-0-1')
        for key in ['rates.csv','solutions.csv','labeled.csv','known.csv']:
            shutil.copyfile(v/key,p/key)
        if i:
            (p/'recover').mkdir(exist_ok=True)
            for key in ['measure.csv.gz','bodies.csv']:
                shutil.copyfile(v/'recover'/key,p/'recover'/key)
def reconstruct(i,ex,w):
    folder=Path('measurements')/('chromatic-more' if i else 'chromatic')
    x=select(pd.read_csv(folder/f'{i:03d}'/'raw.csv.gz'),ex)
    x['broad']=x.selected
    return x
def replay(i,w,cat):
    p=dest/f'{i:03d}'
    f=Path('measurements')
    ex=pd.concat([pd.read_csv(f/y/'visits.csv.gz') for y in ['chromatic','chromatic-more']]).drop_duplicates('exposure').sort_values('mjd')
    x=reconstruct(i,ex,w)
    batch=x[x.broad&(x.span>.0045)&(x.V<23.75)].copy()
    batch['quality']=batch.V+3*batch.err+.6*batch.width+.23*(batch['flags']>0)
    d=batch.sort_values(['quality','id']).head(312)
    m=pd.concat([pd.read_csv(p/f'meas-{k}.csv.gz') for k in range(2)],ignore_index=True)
    assert set(m.objectid)==set(d.id) and m.measid.is_unique and len(m)==d.ndet.sum()
    a=timed(m,ex)
    b=rates(d,a)
    print('field',i,'raw',len(m),'rates',len(b),flush=True)
    if not i:x=pd.concat([x,reconstruct(1,ex,w)],ignore_index=True).drop_duplicates('id')
    x=x.sort_values(['mjd','id']).reset_index(drop=True)
    b=b.sort_values(['mjd','id']).reset_index(drop=True)
    search(x,b,a,w)
    v=pd.read_csv(w/'solutions.csv').sort_values('trial')
    u=pd.read_csv(p/'solutions.csv').sort_values('trial')
    assert list(u.ids)==list(v.ids)
    columns=['power','weak','rms','p','H','r']
    np.testing.assert_allclose(v[columns],u[columns],rtol=.0002,atol=.0003)
    k,s=report(w,x,a,cat)
    l=pd.read_csv(p/'known.csv')
    assert list(k.id)==list(l.id)
    if list(k.name)!=list(l.name):print('MPC catalog has changed since initial screen')
    if i:
        (w/'recover').mkdir()
        shutil.copyfile(p/'recover'/'measure.csv.gz',w/'recover'/'measure.csv.gz')
        h,ident=votes(w,ex,cat)
        remaining=h[h.repeat==0]
        z=ident[ident.id.isin(' '.join(remaining.ids).split())]
        print(z.round(5).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    cat=Catalog()
    with tempfile.TemporaryDirectory() as directory:
        for i in [0,4]:replay(i,Path(directory)/str(i),cat)
