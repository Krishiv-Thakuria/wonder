"""Check the eight untagged fit locations and one held-out case with noisy photometry."""
from south_twofit import *
from south_twoprior import tags
from south_fifth import predictions
from decam_hybridcase import check_all
from decam_angularmodels import retrieve,proximity
def shortlist(r,k):
    t=r[(r.p>.01)&(r.q>15)&(r.e<1)&(r.H<6.2)].copy()
    t['names']=t.ids.map(lambda s:' '.join(str(k.label[i]) for i in s.replace('+',' ').split() if i in k.index))
    v=t[(t['shape']>.75)&(t.spread<1.4)]
    print('with no tag',len(t),sum(t.names==''),'and photometry/shape',len(v),sum(v.names==''),flush=True)
    return t[t.names==''].sort_values(['tile','trial']).reset_index(drop=True)
def rescue(a,d,h,z,raw):
    # Preserve the original photometric error for the missing Q55 source.
    x=raw[raw.object_id==2013876215]
    y=exposures(x.assign(e_mag_psf=.32))
    s=y.assign(id='SM2013876215',code='Q55',sigma=np.hypot(np.hypot(.095,.09),.77*x.e_mag_psf.item()),ratio=1.,expnum=y.image_id)
    v=a[(a.tile==27)&(a.trial==1366)]
    q,u,n=check(v,pd.concat([d,s[d.columns]],ignore_index=True),h,z)
    print('noisy Q55',x.e_mag_psf.item(),'initial',q.p.item(),'held',u.p.item(),'miss',u.err.item(),flush=True)
    return u

def plan(v,d,ex):
    lists=[]
    for j,r in v.iterrows():
        c,x=predictions(r,d,ex,min_groups=3,max_spread=2.5)
        print('slot',j,r.tile,r.trial,'coverage',0 if x is None else len(x),flush=True)
        if x is not None and len(x):lists.append(x.assign(trial=j))
    return pd.concat(lists,ignore_index=True)
def run():
    a,q=gather()
    d=pd.read_csv(base/'points.csv.gz')
    ex=all_visits()
    z,h=hit_data()
    rescue(a,d,h,other(z,ex),pd.read_csv(base/'sky.csv'))
    r=pd.read_csv(base/'refit.csv.gz')
    v=shortlist(r,tags())
    p=base/'outside'
    p.mkdir(exist_ok=True)
    x=plan(v,d,ex)
    x.to_csv(p/'plan.csv',index=False)
    v.to_csv(p/'selection.csv',index=False)
    b=d[d.id.isin(' '.join(v.ids).split())].copy()
    b=b.groupby('id').agg({'mjd':'mean','ra':'mean','dec':'mean','V':'median'}).reset_index()
    if stop():return
    t=retrieve(b,p/'background.csv')
    m=proximity(b,t)
    m.to_csv(p/'static.csv',index=False)
    print(m[m.sep<.8][['id','sep','type','bands5']].round(3).to_string(index=False),flush=True)
    time.sleep(99)
    check_all(p)
if __name__=='__main__':run()
