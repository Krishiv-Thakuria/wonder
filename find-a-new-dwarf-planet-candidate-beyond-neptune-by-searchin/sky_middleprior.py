"""Verify individual measurements and nearby foreground bodies in the middle-season search."""
from south_replay import fields,read,base,evaluate,check
from south_expandedpriors import second
from sky_jointmiddle import folder
from sky_driftfit import measure
import sky_edgereplay as edge
import sky_edgefive as five
import pandas as pd,numpy as np
from pathlib import Path
dest=Path('measurements/middle-season')

def sample():
    d=pd.read_csv(dest/'verified.csv.gz')
    d=d[(d.q>10)&(d.e<1)&(d.rms<.34)&(d.maxerr<.73)]
    c=pd.read_csv(dest/'associations.csv.gz',dtype={'candid':str})
    ids=set(' '.join(d.ids).split())
    c=c[c.oid.isin(ids)]
    return d,c,ids|set(c.candid)

def missing(d,c,g,threshold=1.5):
    a=g[g.gap<threshold].set_index('id')
    z=c.copy()
    z['body']=z.candid.map(a.label)
    b=z.groupby('oid').body.agg(['count','nunique','size'])
    valid=b[(b['count']>=2)&(b['count']==b['size'])&(b['nunique']==1)]
    tags=set(valid.index)|set(a.index)
    return d[d.ids.map(lambda x:not tags.intersection(x.split()))]

def freeze():
    edge.export(dest,folder)
    d,c,ids=sample()
    z=pd.concat([pd.read_csv(f,dtype={'id':str,'label':str,'code':str}) for w in (base,second) for f in sorted(w.glob('fine-*.csv'))])
    a=z[z.id.isin(ids)&(z.arcsec<2.5)&~z.id.str.startswith('ZTF')].sort_values('arcsec').drop_duplicates('id')
    elem=[]
    for name,x in a.groupby('ref'):
        q=read(name)
        elem.append(q[q.label.isin(x.label)][fields].assign(ref=name))
    pd.concat(elem).to_csv(dest/'elements.csv',index=False)
    a[['id','code','mjd','ra','dec','V','label','arcsec']].to_csv(dest/'asteroids.csv',index=False)
    pd.read_csv(folder/'50'/'master-raw.csv').to_csv(dest/'photometry.csv',index=False)

def repeat(full=False):
    edge.check(dest,full)
    d,c,ids=sample()
    a=pd.read_csv(dest/'asteroids.csv',dtype={'id':str,'label':str,'code':str})
    t=pd.read_csv(dest/'elements.csv',dtype={'label':str})
    assert a.id.is_unique and t.label.is_unique and set(t.label)==set(a.label)
    for site,src in [('I41',c.set_index('candid')),('Q55',pd.read_csv(dest/'seeds.csv.gz').set_index('id'))]:
        x=a[a.code==site]
        np.testing.assert_allclose(src.loc[x.id,['ra','dec','mjd']],x[['ra','dec','mjd']],rtol=0,atol=2.e-8)
    h=pd.DataFrame({'idx':np.arange(len(a)),'object':a.label,'arcsec':a.arcsec})
    b=check(a,t,h)
    print('adaptive integrator',len(b),'largest change',max(abs(b.gap-b.fast)))
    evaluate(b,c,d)
    v=missing(d,c,b)
    print('without match',len(v),'groups',len(set(' '.join(v.ids).split())&set(c.oid)))
    g=pd.read_csv(dest/'fits.csv.gz')
    h=pd.read_csv(dest/'hits.csv.gz')
    x=h[(h.control==0)&(h.sep<1)].merge(g,on=['tile','row'])
    assert len(x)==3 and len({tuple(sorted(r.ids.split()+[r.id])) for r in x.itertuples()})==1
    z=measure(pd.read_csv(dest/'photometry.csv'))
    z=z.assign(code='Q55',id='SM'+z.object_id.astype(str))
    y=c[c.oid=='ZTF22aapzhte'].copy()
    y=y.assign(code='I41',id=y.oid,sig=.26,V=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55}))
    five.rows=[2111]
    q=five.run(pd.concat([z,y],ignore_index=True),g[g.tile==50],h[h.tile==50])
    assert abs(q.chi.iat[0]-30.2692)<.01
    return v
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--full',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    repeat(args.full)
