"""Profile all DAD sightlines on a grid of depth and radial velocity."""
from anchors import Arc
from dad_tracks import sample,base,pd,np
from sky import dtype,norm,elements
from ztf_extra import cols


def profile(d):
    x=np.zeros(len(d),dtype=dtype)
    x['code']=b'W84'
    for name in ('mjd','ra','dec'):x[name]=d[name]
    arc=Arc(x)
    item=arc.grid(nr=780,nv=13)
    if item is None:return {}
    state,chi,rms,lo,hi=item
    return dict(**elements(state),residual=rms,chi2=chi,lo=lo,hi=hi,epoch=arc.epoch,**dict(zip(cols,state)))


def run():
    d=sample()
    u=pd.read_csv(base/'screen.csv')
    w=u[(u.itf==0)&u.mpcid.isna()&(u['median'].fillna(999)>5)].copy()
    x=d[d.key.isin(w.key)]
    results=[]
    for i,(k,z) in enumerate(x.groupby('key')):
        results.append(dict(key=k,**profile(z)))
        if (i+1)%100==0:print('tested',i+1,flush=True)
    a=w.merge(pd.DataFrame(results),on='key')
    a['Hbest']=a.V-10*np.log10(a.r)
    a['Hbright']=a.V-10*np.log10(a.hi)
    a.to_csv(base/'profiles.csv',index=False)
    b=a[(a.hi>30)&(a.residual<.32)].copy()
    print('no archive or close known object',len(w),'admissible grid',a.r.count(),'selected',len(b))
    for v in [7,6,5.5,5.0]:
        q=b[b.Hbright<v]
        print('Hbright under',v,len(q),'three or more positions',sum(q.N>=3),'two nights or more',
              sum((q.N>=3)&(q.span>12)),flush=True)
    print(b.nsmallest(22,'Hbright')[['movid','mjd','ra','dec','V','N','span','lo','hi','Hbright','residual']].round(3).to_string(index=False))


if __name__=='__main__':run()
