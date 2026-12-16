"""Independently integrate nominal MPC orbits at the exposure times of linked groups."""
from decam_colorlink import *
from proximity import state
def screen(m,ids,cat):
    found=[]
    for key in sorted(ids):
        x=m[m.objectid==key]
        if not len(x):continue
        r=x.iloc[0]
        name,dist=cat.near(r.mjd,'W84',r.ra,r.dec,1)[0]
        found.append(dict(id=key,name=name,rough=dist))
    a=pd.DataFrame(found)
    a['worst']=np.nan
    for name,u in a[a.rough<180].groupby('name'):
        z=m[m.objectid.isin(u.id)]
        j=np.flatnonzero(cat.name==name).item()
        f=Fit(z.mjd,'W84',z.ra,z.dec,.15,epoch=cat.t[j])
        p=f.evaluate(state(cat,j),f.t,f.obs)[0]
        gap=AS*norm(p-f.v)
        y=z.assign(gap=gap).groupby('objectid').gap.max()
        a.loc[u.index,'worst']=u.id.map(y)
    return a
def report(w,x,m,cat):
    s=pd.read_csv(w/'solutions.csv')
    names=set(' '.join(s.ids).split())
    groups=set()
    if (w/'hits.csv').exists():
        h=pd.read_csv(w/'hits.csv')
        h=h[h.control==0]
        z=pd.read_csv(w/'seeds.csv.gz')
        groups=set(h.id)|set(' '.join(z.loc[h.trial,'ids']).split())
        names|=groups
    a=screen(m,names,cat)
    a.to_csv(w/'known.csv',index=False)
    q=a[a.worst<1.5].set_index('id')
    s['known']=s.ids.map(lambda v:sum(k in q.index for k in v.split()))
    s['separate']=s.ids.map(lambda v:len(set(q.name[k] for k in v.split() if k in q.index)))
    s.to_csv(w/'labeled.csv',index=False)
    print('total',len(s),'all',s.known.value_counts().to_dict(),'distinct bodies',q.name.nunique(),flush=True)
    if groups:
        t=a[a.id.isin(groups)]
        print('predicted groups',len(groups),'measured',len(t),'matched',t[t.worst<1.5].name.value_counts().to_dict(),flush=True)
    y=s[(s.H<5.5)&(s.p>.01)&(s.q>10)&(s.e<1)]
    print('bright',len(y),'0 known',sum(y.known==0),'mixed',sum(y.separate>1))
    print(y.sort_values(['known','p'],ascending=[True,False]).head(8)[['trial','ids','H','p','r','inc','q','known','separate']].round(3).to_string(index=False))
    return a,s
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    fields=p.parse_args().fields
    ex=all_visits()
    w=work/('union-'+'-'.join(map(str,fields)))
    x,_,m=inputs(fields,ex)
    report(w,x,m,Catalog())
