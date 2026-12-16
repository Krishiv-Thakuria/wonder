"""Check unselected singletons and ZTF group positions with offset controls."""
from south_twodata import *
from south_crossfields import area,south
from ztf_extra import build,match,keys
from sky_joint import alerts,grid,query,path
from season_fifth import negative

def fields_to_test():
    for r in pd.read_csv(area/'fields.csv').itertuples():
        yield 'W84',r.field,(r.ra,r.dec,r.size+.08),area/f'w84-{r.field:04d}.csv.gz'
    q=south()
    for r in fields().itertuples():
        x=q[q.field==r.tile]
        if len(x):yield 'Q55',r.tile,(r.ra,r.dec,r.radius+.08),x
    for j,b in enumerate(grid()):
        if not path(query(*b)).exists():continue
        yield 'I41',j,(b[0],b[1],b[2]+.09),j

def run():
    a,q=gather()
    b=q.set_index('id')
    d=a[negative(a[pa.cols].to_numpy())].copy().reset_index(drop=True)
    d['token']=np.arange(len(d))
    j=np.asarray([b.index.get_indexer(s.split()) for s in d.ids])
    assert j.min()>=0
    d[keys]=j[:,[0,1,1,2]]
    u=vec(q.ra,q.dec)[j]
    print('trials',len(d),flush=True)
    fn=build(base)
    tests=[];hits=[]
    for site,i,center,src in fields_to_test():
        if stop():return
        ix=AS*norm(u-vec(*center[:2])).min(axis=1)<3600*(center[2]+9.)
        if not ix.any():continue
        v=d[ix].reset_index(drop=True)
        x=pd.read_csv(src) if site=='W84' else alerts(i) if site=='I41' else src
        if not len(x):continue
        z,c=match(fn,x,v,center,base,window=4650,station=site,seeds=q)
        tests.append(dict(site=site,field=i,arcs=len(v),sources=len(x),dates=c[0],inside=c[1],matches=c[2]))
        if not len(z):continue
        z=z[z.sep<3.6].copy()
        if not len(z):continue
        m=x.iloc[z.member].reset_index(drop=True)
        z=z.reset_index(drop=True)
        z[['ra','dec','mjd','V']]=m[['ra','dec','mjd','V']]
        z['code']=site
        z['field']=i
        z['token']=v.token.to_numpy()[z.trial]
        z['dV']=np.nan if site=='I41' else z.V-v.V.to_numpy()[z.trial]
        hits.append(z)
    t=pd.DataFrame(tests)
    t.to_csv(base/'survey.csv',index=False)
    print(t.groupby('site')[['sources','dates','inside','matches']].sum().to_string(),flush=True)
    if hits:
        h=pd.concat(hits,ignore_index=True).sort_values('sep').drop_duplicates(['token','id','control'])
        h=h.drop(columns=['trial','member']).merge(d[['token','trial','tile','ids','radius','H','loss','power','gain']],on='token')
        h.to_csv(base/'hits.csv',index=False)
        print('all',len(h),'central',sum(h.control==0))
        print(h[h.control==0].nsmallest(12,'sep')[['tile','trial','sep','code','id','V','dV','radius','H','loss']].round(4).to_string(index=False))
if __name__=='__main__':run()
