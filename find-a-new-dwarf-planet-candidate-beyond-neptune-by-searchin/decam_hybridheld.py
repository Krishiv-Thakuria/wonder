"""Predict every unused visit inside the patch after refitting the measured rates."""
from decam_hybridverify import *
def shortlist(a):
    return a[(a.e<1)&(a.q>10)&(a.p>.01)&(a.high<.69)&(a.nights>=4)]
def recover(f,x,d):
    t,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    pos,cov,_=f.predict(t,'W84')
    u=vec(*pos.T)
    z=vec(d.ra,d.dec)
    delta=AS*np.einsum('nij,nj->ni',basis(u)[ix,:2],z-u[ix])
    margin=norm(delta)
    dt=np.min(abs(t[:,None]-x.mjd.to_numpy()),axis=1)
    free=dt[ix]>.52
    width=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    keep=free&(margin<37.)&(width[ix]<7.)
    k=ix[keep]
    hits=d[keep][['id','ra','dec','mjd','V','expnum','filter','err']].reset_index(drop=True)
    hits['formal']=width[k]
    hits['dV']=hits.V-x.V.median()
    dist=norm(delta[keep,None,:]-offsets)
    hits['control']=dist.argmin(axis=1)
    hits['sep']=dist.min(axis=1)
    err=delta[keep]-offsets[hits.control]
    w=np.linalg.inv(cov[k]+np.eye(2)*.25**2)
    hits['sigma']=np.sqrt(np.einsum('ni,nij,nj->n',err,w,err))
    return hits[hits.sep<4.5],int(sum(free&(width[ix]<7.)))
def query(w):
    a=pd.read_csv(w/'input.csv')
    m=pd.read_csv(w/'measure.csv.gz')
    ex=all_visits()
    y=timed(m,ex)
    d=shortlist(pd.read_csv(w/'checked.csv'))
    regions={key:f for key,ra,dec,r,f in patches()}
    allrows=[];trials=[]
    g=Gravity(55000.,62000.)
    for key,r in d.groupby('patch'):
        raw=pd.read_csv(regions[key])
        b=prepare(raw[raw.ndet==1],ex,wide=True).dropna(subset=['V']).drop_duplicates('id')
        for _,p in r.iterrows():
            i=p['index']
            x=y[y.objectid.isin(a.iloc[i]['all'].split())]
            f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=p.epoch)
            f.g=g
            f.solve(p[cols].to_numpy(float))
            h,n=recover(f,x,b)
            seeing=ex.set_index('exposure').fwhm
            quality=x.fwhm/seeing.loc[x.exposure].to_numpy()
            trials.append(dict(index=i,n=n,width=sum(quality.between(.54,1.76)),flags=sum(x['flags']==0),positions=len(x)))
            if len(h):allrows.append(h.assign(trial=i))
    t=pd.DataFrame(trials)
    v=pd.concat(allrows,ignore_index=True)
    t.to_csv(w/'quality.csv',index=False)
    v.to_csv(w/'unused.csv.gz',index=False)
    return report(t,v)
def report(t,v):
    s=v[(abs(v.dV)<1.1)&(v.sigma<3.6)&(v.sep<1.6)]
    print('trials',len(t),'tests',t.n.sum(),'all widths',sum(t.width==t.positions),'all unflagged',sum(t['flags']==t.positions))
    print('counts',s.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    print(t.to_string(index=False))
    print(s[s.control==0].nsmallest(8,'sigma')[['trial','id','mjd','sep','dV','sigma','expnum']].round(4).to_string(index=False))
if __name__=='__main__':query(workspace/'audit')
