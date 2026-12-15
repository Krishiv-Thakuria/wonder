"""Fit individual observations to a gravitational orbit and predict independent groups."""
from parallax_sites import *
from orbit import Fit,Gravity
from sky import elements
from scipy.stats import chi2
def noise(code):
    return np.where(code.isin(['568','W84','X05','T09','T14','F51','F52']),.165,
                    np.where(code=='645',.205,.28))
def corrected(b,r,gravity):
    f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,noise(b.code),epoch=r.epoch)
    f.g=gravity
    return f.solve(r[cols].to_numpy(float))
def check(f,d,z):
    dist=norm(vec(d.ra,d.dec)-vec(z.ra.iloc[1],z.dec.iloc[1]))*AS/3600.
    x=d[(dist<12+abs(d.mjd-z.mjd.iloc[1])*.011)&(~d.uid.isin(z.uid))&
         (abs(d.V-z.V.median())<2.5)&(d.mjd>49390)].copy()
    x=x[np.min(abs(x.mjd.to_numpy()[:,None]-z.mjd.to_numpy()),axis=1)>.45]
    if not len(x):return x.assign(z=np.nan,sep=np.nan)
    rd,c,_=f.predict(x.mjd.to_numpy(),x.code.to_numpy())
    v=vec(*rd.T)
    xy=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(x.ra,x.dec)-v)
    x['sep']=norm(xy)
    x['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    x['z']=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+np.eye(2)*.27**2),xy))
    return x
def run():
    d,w=combined()
    g=Gravity(48500.,61800.)
    cat=Catalog(root)
    a=pd.read_csv(folder/'seeds.csv.gz')
    out=[]
    near=[]
    for j,r in a.sort_values('loss').iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists():break
        z=d.loc[list(map(int,r.ids.split()))]
        b=positions(z,w)
        try:f=corrected(b,r,g)
        except (ValueError,np.linalg.LinAlgError) as exc:
            print('failed',j,str(exc)[:80],flush=True)
            continue
        e=elements(f.state)
        p=chi2.sf(f.chi2,2*len(b)-6)
        h=np.nanmedian(b.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs)))
        info=dict(trial=j,n=len(b),groups=' '.join(z.name),ids=r.ids,codes=r.codes,minS=z.S.min(),maxS=z.S.max(),
            H=h,rms=f.rms,largest=max(norm(f.res)),p=p,days=np.ptp(b.mjd),dV=np.ptp(z.V),loss=r.loss,
            epoch=f.epoch,**dict(zip(cols,f.state)),**e)
        if p>.0001 and 0<=e['e']<1:
            m=z.iloc[1]
            label,sep=cat.near(m.mjd,m.code,m.ra,m.dec,1)[0]
            x=check(f,d,z)
            close=x[(x.sep<25)|(x.z<7)].copy()
            if len(close):near.append(close.assign(trial=j))
            info.update(name=label,prior=sep,sep=x.sep.min(),best=x.z.min())
            if info['minS']>2 or info['best']<5 or sep<30:
                print(j,info['groups'],'r H rms p best sep prior',np.round([info[k] for k in ['r','H','rms','p','best','sep','prior']],4),flush=True)
        out.append(info)
        if len(out)%25==0:
            print('completed',len(out),flush=True)
            pd.DataFrame(out).to_csv(folder/'progress.csv',index=False)
    pd.DataFrame(out).sort_values('trial').to_csv(folder/'final.csv',index=False)
    if near:pd.concat(near,ignore_index=True).to_csv(folder/'near.csv',index=False)
if __name__=='__main__':run()
