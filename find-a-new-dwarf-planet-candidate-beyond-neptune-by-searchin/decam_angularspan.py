"""Predict further seasons using a deterministically thinned initial orbit family."""
from decam_angulargraph import *
from canfind_span import dates,prior
def generate(i,ks,ex):
    w=work/str(i)
    x=points(w,ex)
    groups=pd.read_csv(w/'groups.csv').set_index('k')
    for k in ks:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        p=w/f'extend-{k}'
        p.mkdir(exist_ok=True)
        y=x[x.objectid.isin(groups.loc[k].ids.split())]
        assert y.expnum.is_unique
        b=profile(y,nr=485,nv=25)
        s=b[b.delta<9.]
        if len(s)>422:s=s.iloc[np.linspace(0,len(s)-1,422).astype(int)]
        print('region',i,k,'points',len(y),'states',len(s),flush=True)
        y.to_csv(p/'motion.csv',index=False)
        s.to_csv(p/'family.csv',index=False)
        q=dates(s,ex)
        q.to_csv(p/'visits.csv',index=False)
        if len(q):print('deep',q[q.depth95>23.0].night.nunique(),flush=True)
        prior(s,lo=55000.,hi=61450.).to_csv(p/'itf.csv',index=False)
if __name__=='__main__':
    ex=all_visits()
    generate(1010,[1,0],ex)
    generate(1007,[5,3,4],ex)
