"""Explain the excess prediction count by counting reuse of published observations."""
from four_mixed import *
from four_collect import saved,load
from rubin_within_prior import original
from proximity import state
from orbit import Fit
names={25:'(523704) 2014 HB200',44:'(533028) 2014 AL55',26:'(523769) 2014 WS510'}
def collect():
    cat=Catalog()
    states=[]
    tables=[]
    hits=[]
    for i in range(45):
        w=folder(15850)/f'{i:03d}'
        if not (w/'seeds.csv').exists():continue
        h=pd.read_csv(w/'hits.csv')
        b=pd.read_csv(w/'positions.csv')
        s=pd.read_csv(w/'seeds.csv')
        h=h[h.control==0].merge(s[['trial','ids']],on='trial',validate='many_to_one').merge(b,on='id',validate='many_to_one')
        h=h.assign(tile=i)
        hits.append(h)
    v=pd.concat(hits,ignore_index=True)
    v.to_csv(saved/'deepmix-extra.csv',index=False)
    for i,name in names.items():
        j=np.flatnonzero(cat.name==name).item()
        states.append(dict(tile=i,name=name,epoch=cat.t[j],**dict(zip(cols,state(cat,j)))))
        b=original(name)
        print(name,len(b),flush=True)
        tables.append(b.assign(tile=i))
    pd.concat(tables).to_csv(saved/'deepmix-mpc.csv',index=False)
    pd.DataFrame(states).to_csv(saved/'deepmix-initial.csv',index=False)
def tally():
    s,a,b=load('deepmix')
    v=pd.read_csv(saved/'deepmix-extra.csv')
    m=pd.read_csv(saved/'deepmix-mpc.csv',dtype={'code':str})
    st=pd.read_csv(saved/'deepmix-initial.csv')
    assert s.hits0.sum()==len(v)
    print('trials',len(v),'different visits',v.id.nunique(),'repeated targets',sum(v.id.duplicated()))
    print('known previous five-night paths',sum(a.ids.isin(load('mixed')[1].ids)))
    use=[]
    for _,r in st.iterrows():
        x=m[m.tile==r.tile]
        f=Fit(x.mjd,x.code,x.ra,x.dec,.2,epoch=r.epoch,limits=(55000.,61500.)).solve(r[cols].to_numpy(float))
        z=v[v.tile==r.tile].copy()
        rd,c,_=f.predict(z.mjd.to_numpy(),'W84')
        z['errcat']=AS*norm(vec(*rd.T)-vec(z.ra,z.dec))
        w=x[x.code=='W84']
        if len(w):
            delta=np.abs(z.mjd.to_numpy()[:,None]-w.mjd.to_numpy())*86400.
            z['dt']=delta.min(axis=1)
            p=w.iloc[delta.argmin(axis=1)]
            z['sepmpc']=AS*norm(vec(p.ra,p.dec)-vec(z.ra,z.dec))
        print(r['name'],len(x),f.rms,len(w),'W84')
        print(z.groupby('id').agg(n=('trial','size'),pred=('errcat','min'),**({'sep':('sepmpc','min'),'sec':('dt','min')} if len(w) else {})).round(3).to_string())
        use.extend(z[z.errcat<1.].index)
    print('reused',len(use),'visits',v.loc[use].id.nunique(),'left',len(v)-len(use))
    print('controls',s[['hits'+str(i) for i in range(1,9)]].sum().to_list())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:collect()
    tally()
