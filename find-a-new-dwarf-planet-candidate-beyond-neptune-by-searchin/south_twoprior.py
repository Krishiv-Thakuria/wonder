"""Test individual DECam and SkyMapper positions of the two-motion triples."""
from south_twodata import *
import south_expandedpriors as fg
where=base/'foreground'
def select():
    a,q=gather()
    x=dm.combined()
    x=x[(x.id1+'+'+x.id2).isin(q.id)]
    y=[x.assign(mjd=x['t'+k],id=x['id'+k],code='W84',ra=x['ra'+k],dec=x['dec'+k],V=x['m'+k]) for k in '12']
    h=pd.read_csv(base/'hits.csv')
    keys=['id','code','mjd','ra','dec','V']
    d=pd.concat([b[keys] for b in [q[q.source!='split'],*y,h[h.control==0]]],ignore_index=True)
    d=d.drop_duplicates('id')
    assert set(' '.join(a.ids).replace('+',' ').split())<=set(d.id)
    print('positions',len(d),d.code.value_counts().to_dict(),flush=True)
    return d
def run():
    where.mkdir(exist_ok=True)
    if not (where/'targets.csv.gz').exists():select().to_csv(where/'targets.csv.gz',index=False)
    for name in ['NUMBR','UNNUM']:
        if stop():return
        if not (where/f'fine-{name}.csv').exists():fg.run(name,where)
def tags(p=where):
    m=pd.concat([pd.read_csv(f,dtype={'label':str,'id':str}) for f in p.glob('fine-*.csv')],ignore_index=True)
    return m[m.arcsec<1.5].sort_values('arcsec').drop_duplicates('id').set_index('id')
if __name__=='__main__':run()
