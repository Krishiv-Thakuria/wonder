"""Foreground screen for the remaining southern fields, including fainter seeds."""
from south_matches import *
from sky_jointmiddle import folder as middle

second=directory/'additional'
def more(p=second):
    p.mkdir(exist_ok=True)
    keys=['id','code','mjd','ra','dec','V']
    q=[targets()]
    def add(a):q.append(a[keys])
    for w in (middle,):
        s=pd.concat([pd.read_csv(g) for g in sorted(w.glob('*/seeds.csv.gz'))],ignore_index=True).drop_duplicates('id')
        add(s)
        z=pd.read_csv(w/'associations.csv.gz',dtype={'candid':str})
        add(z.assign(id=z.candid,code='I41',V=z.magpsf))
    for g in sorted(area.glob('*-clean/*/seeds.csv.gz')):
        a=pd.read_csv(g)
        add(a)
    for g in sorted(area.glob('*-clean/*/hits.csv')):
        add(pd.read_csv(g))
    for g in sorted(area.glob('*-clean/*/case-*/positions.csv')):
        a=pd.read_csv(g)
        add(a)
    d=pd.concat(q,ignore_index=True)
    assert d.id.notna().all()
    d=d[d.mjd.between(55500.,61500.)].drop_duplicates(['id','mjd','code'])
    first=pd.read_csv(base/'targets.csv.gz',dtype={'id':str,'code':str})
    def key(x):return x.id+'_'+(x.mjd*100000).round().astype('int64').astype(str)
    d=d[~key(d).isin(key(first))]
    print('new rows',len(d),d.groupby('code').size().to_dict(),flush=True)
    d.to_csv(p/'targets.csv.gz',index=False)

def run(name,p=second):
    assert (p/'targets.csv.gz').exists()
    batch(p,name)
    if not stop():refine(p,name)

if __name__=='__main__':more()
