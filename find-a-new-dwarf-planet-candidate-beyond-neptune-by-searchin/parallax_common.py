"""Test fixed light at the most frequently used positions in bright orbit hypotheses."""
from parallax_sitefit import *
from hsc_static import retrieve,measure,requests
from hsc_all import area
import re
def select():
    d,w=combined()
    a=pd.read_csv(folder/'fixed.csv')
    s=pd.read_csv(folder/'shared.csv')
    v=a[(a.H<5.5)&(a.p>.01)&(a.e<1)&(~a.trial.isin(s[s.z>8].trial))].copy()
    return d,v
def checks(cap=80):
    d,v=select()
    print('fit count',len(v),'positions',len(set(' '.join(v.ids).split())),flush=True)
    used=set()
    tested=[]
    errors=0
    attempts=0
    while len(v):
        if (ROOT/'halt').exists() or (work/'stop').exists() or (area/'stop').exists():return
        count=Counter(int(t) for t in ' '.join(v.ids).split() if int(t) not in used)
        if not count:break
        k=max(count,key=lambda k:(count[k],-d.loc[k].V,-k))
        used.add(k)
        r=next(d.loc[[k]].itertuples())
        if not re.fullmatch('[A-Za-z0-9_-]+',r.name):continue
        # Multi-night or reused designations need a position-specific cache key.
        if sum(d.name==r.name)>1:r=r._replace(name=r.name+'-p'+str(k))
        path=area/(r.name+'.fits')
        cached=path.exists()
        if not cached and attempts>=cap:continue
        if not cached:attempts+=1
        mask=v.ids.map(lambda ids:str(k) in ids.split())
        ids=' '.join(map(str,v.loc[mask].trial))
        try:
            h,a=retrieve(r)
            if a.ndim!=3 or 'BANDS' not in h:raise ValueError('no data')
            z=measure(h,a,r)
            n=sum(z.get(b,0.)>=3 for b in 'griz')
            caution=(z['center']>=6 and n>=2)
            tested.append(dict(uid=k,trials=ids,V=r.V,bands=n,flag=caution,**z))
            print(k,r.name,round(r.V,2),ids,'center',round(z['center'],2),'bands',n,'flag',caution,flush=True)
            if caution:v=v[~mask]
            pd.DataFrame(tested).to_csv(folder/'static.csv',index=False)
            errors=0
            if not cached:time.sleep(42)
        except (ValueError,requests.RequestException,KeyError,IndexError) as e:
            print('issue',r.name,type(e).__name__,str(e)[:80],flush=True)
            errors+=1
            if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(60)
    print('unresolved',len(v),v.trial.to_list(),flush=True)
if __name__=='__main__':checks()
