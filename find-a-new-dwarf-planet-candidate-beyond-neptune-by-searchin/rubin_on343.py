"""Retrospective visit-pattern and shifted-position controls for 2025 ON343."""
from rubin_five_years import *
from scipy.spatial import cKDTree
def shifted(d):
    x=d[(d['flags']<=3)&(abs(d['diff'])<1.45)].copy()
    # A data-driven sensitivity check. A translated sequence reuses the
    # real epochs and sky texture. It does not resample search selection.
    xy=x[['east','north']].to_numpy()
    date=x.mid.astype(int).to_numpy()
    print('photometric subset',len(x),len(set(date)),'nights')
    control=np.mgrid[-12:13,-12:13].reshape(2,-1).T*3.25
    control=control[norm(control)<=39.]
    for radius in [1.1,1.5,2.0]:
        count=[]
        agree=[]
        for center,ix in zip(control,cKDTree(xy).query_ball_point(control,radius)):
            n=len(set(date[ix]))
            count.append(n)
            yes=any(date[j]!=date[k] and norm(xy[j]-xy[k])<.4 for j in ix for k in ix if j<k)
            agree.append(yes)
        on=norm(control)==0
        print('radius',radius,'true nights',np.array(count)[on],'pair',np.array(agree)[on],
              'off',sum(np.array(count)[~on]>=2),'consistent',sum(np.array(agree)[~on]),'total',sum(~on))
    i,j=cKDTree(xy).query_pairs(.4,output_type='ndarray').T
    use=(date[i]!=date[j])&(norm(xy[i])<39)&(norm(xy[j])<39)
    print('distinct-night pairs with <0.4 differential displacement',sum(use))
    for p,q in zip(i[use],j[use]):
        print(x.expnum.iloc[p],x.expnum.iloc[q],norm(xy[p]-xy[q]))
def run():
    label='2025 ON343'
    d=pd.read_csv(saved/'ON343-cones.csv.gz')
    shifted(d)
    w,a=sources()
    raw,follow,b=next(u for u in (load(i,k,'',False) for i,k in groups+known) if u[2]['name']==label)
    rec=pd.read_csv(saved/'ON343-matches.csv')
    p=to_obs(raw)
    y=to_obs(follow)
    extra=~follow.measurement_id.isin(a.diaSourceId).values
    f=solve(p,b[cols].to_numpy(float),b.epoch)
    g=solve(np.r_[p,y[~extra]],f.state,f.epoch)
    old=ground(rec)
    print('baseline before five',offsets(g,y[extra])[0])
    h=solve(np.r_[p,y[~extra],old],g.state,g.epoch)
    print('with 2018 before five',offsets(h,y[extra])[0])
    joint=solve(np.r_[p,y,old],h.state,h.epoch)
    for x in [old,old[:1],old[-1:]]:
        u=solve(np.r_[p,x],joint.state,joint.epoch)
        miss,sig=offsets(u,y)
        print('2018 exposures',len(x),'max 2026',miss.max(),'sigma',max(sig))
    for i in range(len(old)):
        u=solve(np.r_[p,y,old[i:i+1]],g.state,g.epoch)
        print('only',rec.expnum.iloc[i],'added to two-season solution',offsets(u,old)[0])
if __name__=='__main__':run()
