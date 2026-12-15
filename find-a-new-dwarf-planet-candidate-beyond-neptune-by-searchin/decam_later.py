"""Search looser single and merged NSC entries in the predicted 2014 strips."""
from decam_blends import *
from season_fifth import refine
def matching(stop):
    ex=pd.read_csv(saved/'windows.csv')
    records=[]
    for i,q in enumerate(boxes()):
        if not 2<=i<stop or not file(sql(*q)).exists():continue
        a=get(sql(*q))
        if len(a):records.append(a.assign(box=i))
    a=pd.concat(records,ignore_index=True).drop_duplicates('id')
    u=groups(a,ex)
    d=a.merge(u[~u.id.duplicated(keep=False)],on='id')
    print('raw',len(a),'verified epochs',len(d),'merged',sum(d.ndet>1),flush=True)
    return d
def screen(d,y):
    # Make a dense curve using actual per-visit parallax including light time.
    st,e,_=cloud(d,.015,35)
    q=y[y.rmag.between(21.2,23.8)&(y.band=='r')].copy()
    t,ix=np.unique(q.mid.to_numpy(),return_inverse=True)
    obs=observer(t,'W84')
    v=vec(q.ra,q.dec)
    s=[]
    for i,utc in enumerate(t):
        sel=np.flatnonzero(ix==i)
        pos=predict(st,np.array([tdb(utc)-e]),obs[i:i+1])[0][:,0]
        gap,j=cKDTree(pos).query(v[sel])
        z=q.iloc[sel].copy()
        z['miss']=gap*AS
        z[cols]=st[j]
        s.append(z)
    b=pd.concat(s,ignore_index=True).sort_values('miss')
    b=b[b.miss<24].copy()
    n=len(b)
    if not n:return b
    xyz=np.concatenate([np.tile(vec(d.ra,d.dec),(n,1,1)),vec(b.ra,b.dec)[:,None,:]],axis=1)
    o=np.concatenate([np.tile(observer(d.mjd.values,'W84'),(n,1,1)),observer(b.mid.values,'W84')[:,None,:]],axis=1)
    dt=np.c_[np.tile(tdb(d.mjd.to_numpy()),(n,1)),tdb(b.mid.to_numpy())]-e
    u,l=refine(b[cols].to_numpy(copy=True),dt,o,xyz)
    st,rms=refine(u,dt,o,xyz)
    b[cols]=st
    b['epoch']=e
    b['rms']=rms
    b['radius']=norm(st[:,:3])
    b['inc']=[elements(v)['inc'] for v in st]
    b['q']=[elements(v)['q'] for v in st]
    print('matches',len(b),'rms<.13',sum(b.rms<.13),flush=True)
    print(b.head(6)[['id','ndet','mid','rmag','rerr','flags','miss','rms','radius','inc','q']].round(4).to_string(index=False))
    return b
def second(h):
    rows=[]
    for j,x in h[h.rms<.15].iterrows():
        z=h[abs(h.mid-x.mid)>2].copy()
        if not len(z):continue
        t=z.mid.to_numpy()
        v=predict(x[cols].to_numpy(float)[None,:],tdb(t)-x.epoch,observer(t,'W84'))[0][0]
        gap=AS*norm(v-vec(z.ra,z.dec))
        rows.append(dict(id=x.id,other=z.id.iat[gap.argmin()],miss=gap.min()))
    if rows:
        print('independent night',pd.DataFrame(rows).nsmallest(6,'miss').to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',type=int)
    args=p.parse_args()
    if args.freeze:matching(args.freeze).to_csv(saved/'strip.csv',index=False)
    b=screen(verify(),pd.read_csv(saved/'strip.csv'))
    if len(b):second(b)
