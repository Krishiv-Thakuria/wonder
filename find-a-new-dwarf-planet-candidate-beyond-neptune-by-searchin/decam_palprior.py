"""Find prior identities among the input pairs and among the follow-up alerts separately."""
from decam_paltest import archive,out,pd,np,AS,norm,vec,Fit,cols,argparse
from known import Catalog
from proximity import state
def data():
    x=pd.read_csv(archive/'original.csv',dtype={'source':str})
    z=pd.read_csv(archive/'new.csv',dtype={'candid':str})
    return pd.concat([x,z.assign(code='I41',name=z.oid,source=z.candid)],ignore_index=True).drop_duplicates(['source','code'])
def freeze(d):
    from parallax_four import root
    c=Catalog(root)
    ids=set()
    for r in d.groupby('name').head(1).itertuples():
        name,sep=c.near(r.mjd,r.code,r.ra,r.dec,1)[0]
        if sep<25:ids.add(name)
    q=[]
    for name in sorted(ids):
        j=np.flatnonzero(c.name==name).item()
        q.append(dict(body=name,epoch=c.t[j],**dict(zip(cols,state(c,j)))))
    pd.DataFrame(q,columns=["body","epoch"]+list(cols)).to_csv(archive/'catalog.csv',index=False)
    tables=[pd.read_csv(p,dtype={'source':str}) for p in sorted((out/'prior').glob('*-jpl.csv'))]
    tables+=[pd.read_csv(p,dtype={"source":str}) for p in sorted((out/"pal"/"prior").glob("*.csv"))]
    u=pd.concat(tables,ignore_index=True).drop_duplicates(["body","source"])
    u=u[u.source.isin(d.source)&(u.miss<1.5)]
    u[['source','body','code','mjd','jplra','jpldec','miss']].to_csv(archive/'horizons.csv',index=False)
def verify(d):
    known=pd.read_csv(archive/'catalog.csv')
    b=pd.read_csv(archive/'horizons.csv',dtype={'source':str})
    found=[]
    for _,r in known.iterrows():
        f=Fit(d.mjd,d.code,d.ra,d.dec,.20,epoch=r.epoch,limits=(49000.,61800.))
        pos=f.evaluate(r[cols].to_numpy(float),f.t,f.obs)[0]
        gap=AS*norm(pos-f.v)
        found.append(d.assign(body=r.body,miss=gap)[gap<1.5])
    u=b.merge(d,on=['code','source'],validate='many_to_one')
    np.testing.assert_allclose(u.mjd_x,u.mjd_y,atol=1e-7,rtol=0)
    np.testing.assert_allclose(norm(vec(u.jplra,u.jpldec)-vec(u.ra,u.dec))*AS,u.miss,atol=1e-5)
    z=pd.concat(found+[u],ignore_index=True).sort_values('miss').drop_duplicates(['code','source'])
    print(z.groupby('body').miss.agg(['size','max']).round(4))
    m=d.merge(z[['source','code','body']],on=['source','code'],how='left',validate='one_to_one')
    s=pd.read_csv(archive/'seeds.csv').set_index('trial')
    q=pd.read_csv(archive/'gravity.csv')
    rows=[]
    distinct=set()
    complete=set()
    a=pd.read_csv(archive/'original.csv',dtype={'source':str})
    y=pd.read_csv(archive/"new.csv",dtype={"candid":str})
    for r in q.itertuples():
        ids=set(map(int,s.loc[r.trial].ids.split()))
        v=m[m.source.isin(a[a.uid.isin(ids)].source)|m.source.isin(y[y.oid==r.id].candid)]
        assert len(v)==r.n
        distinct.add(tuple(sorted(v.source)))
        if v.body.notna().all():complete.add(tuple(sorted(v.source)))
        rows.append(dict(trial=r.trial,n=r.n,hits=v.body.count(),names=v.body.nunique(),bodies=' / '.join(sorted(v.body.dropna().unique())),rms=r.rms))
    h=pd.DataFrame(rows)
    print('different sets',len(distinct),'complete',len(complete))
    print('sources',len(d),'matched',len(z),'bodies',z.body.nunique(),'any',sum(h.hits>0),'all',sum(h.hits==h.n),'several',sum(h.names>=2))
    print(h[h.hits==h.n].to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    d=data()
    if a.freeze:freeze(d)
    verify(d)
