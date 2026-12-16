"""Prioritize coherent three-season orbits and omit every exposure from the fitted nights."""
from decam_angularpredict import *
def choose(i):
    w=work/str(i)
    f=w/'orbits-tagged.csv'
    if not f.exists():return pd.DataFrame()
    a=pd.read_csv(f)
    t=a[(a.matched==0)&(a.p>.01)&(a.e<1)&(a.q>15.)&(a.H<5.8)&(a.dV<1.05)].copy()
    t['field']=i
    t['ranking']=t.weak+.3*np.log1p(t.power)+1.3*t.width+.2*t.p-.8*t.dV
    return t
def live(ids):
    ex=all_visits()
    q=pd.concat([choose(i) for i in ids]).sort_values('ranking',ascending=False)
    print('available',len(q),'pass width',sum(q.width),flush=True)
    for j,b in q.groupby('field'):
        w=work/str(j)
        p=w/'best';p.mkdir(exist_ok=True)
        m=pd.read_csv(w/'measure.csv.gz')
        m=m[m.objectid.isin(' '.join(b.ids).split())]
        b.to_csv(p/'four.csv',index=False)
        m.to_csv(p/'measure.csv.gz',index=False)
    for r in q.itertuples():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        p=work/str(r.field)/'best'
        plan=p/f'plan-{r.trial}.csv'
        dest=p/f'objects-{r.trial}.csv.gz'
        if dest.exists():continue
        d=pd.read_csv(p/'four.csv')
        m=pd.read_csv(p/'measure.csv.gz')
        night=(m[m.objectid.isin(r.ids.split())].mjd-.6).astype(int)
        a=forecast(p,d.index[d.trial==r.trial][0],ex)
        a['night']=(a.mid-.6).astype(int)
        a=a[~a.night.isin(night)].drop_duplicates('night').head(23)
        if not len(a):continue
        a.to_csv(plan,index=False)
        x=a.assign(ra=a.pra,dec=a.pdec)
        z=retrieve(x,dest,.0041)
        print('field',r.field,'trial',r.trial,'H',round(r.H,2),'dV',round(r.dV,2),'dates',len(a),'entries',len(z),flush=True)
        check(a,z[z.deltamjd<.39])
        time.sleep(90)
if __name__=='__main__':live([1009,1010,1011])
