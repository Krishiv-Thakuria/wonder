"""Predict a third apparition across surveys from 2015 plus a possible second."""
from decam_junealerts import *
from decam_juneslits import get as slits

def combine():
    i=pd.read_csv(p.parent/'combined'/'objects.csv.gz')
    i['mjd']=i.mid
    i['sig']=np.clip(np.hypot(np.maximum(i.raerr,i.decerr),.085),.102,.27)
    i['code']='W84'
    i=i[(i.deltamjd<.043)&(i.fwhm<2.18)].assign(src='NSC')
    a=slits().assign(src='slit')
    if (p/'screened.csv').exists():
        h=pd.read_csv(p/'screened.csv')
        a=a[~a.id.isin(h[h.deltamjd>.16].id)]
    dd=[]
    for f in (p/'delve').glob('*.csv'):
        if f.name=='visits.csv':continue
        j=pd.read_csv(f)
        if not len(j):continue
        j['sig']=np.clip(.085+j.magerr_psf*.52,.115,.268)
        j['id']=j.id+'_'+j.expnum.astype(str)
        dd.append(j.assign(src='DELVE',code='W84'))
    r=alerts()
    r=r[(r.templateflux<1.85*r.psfflux)|r.templateflux.isna()].assign(src='Rubin')
    itf=tracklets()
    itf=itf[itf.code.isin(['568','T09','W84','F51','F52','X05','G96','V00','G37'])].copy()
    itf['id']='I'+itf.id+'_'+itf.index.astype(str)
    itf=itf.assign(src='ITF')
    cols=['id','src','code','mjd','ra','dec','V','sig']
    obs=pd.concat([k[cols] for k in [a,i,r,itf]+dd],ignore_index=True)
    obs=obs[(abs(obs.mjd-57180)>110)&obs.mjd.between(54010,61800)&
            (obs.V.between(21.22,24.13)|obs.V.isna())].dropna(subset=['ra','dec','sig'])
    obs['season']=np.round((obs.mjd-57180.)/365.25).astype(int)
    return obs.drop_duplicates('id').reset_index(drop=True)

def fit(x,d,r,g):
    z=pd.concat([x,d],ignore_index=True)
    f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=r.epoch)
    f.g=g
    f.solve(r[statecols].to_numpy(float))
    return f
def searchall(x,d,starts,outdir,limit=720):
    g=Gravity(54000.,61900.)
    ti,idx=np.unique(np.column_stack((d.mjd,pd.factorize(d.code)[0])),axis=0,return_inverse=True)
    k=np.unique(idx,return_index=True)[1]
    t=tdb(ti[:,0]);o=observer(ti[:,0],d.iloc[k].code.to_numpy())
    v=vec(d.ra,d.dec);rows=[]
    n=0
    for j,r in enumerate(starts.head(limit).itertuples()):
        if (ROOT/'halt').exists() or (outdir/'stop').exists():break
        w=starts.iloc[j]
        if j%40==0:print('seed',j,'bound',n,'matches',len(rows),flush=True)
        try:f=fit(x,d[d.id==r.id],w,g)
        except (RuntimeError,ArithmeticError,ValueError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if el['e']>=1. or el['q']<12. or f.chi2>48.:continue
        n+=1
        u,du,_=f.evaluate(f.state,t,o)
        b=basis(u)[:,:2]
        J=(b@du)*AS
        cov=J@f.cov@J.swapaxes(1,2)
        res=(b[idx]@(v-u[idx])[:,:,None])[:,:,0]*AS
        mat=cov[idx]+np.eye(2)*(d.sig.to_numpy()**2+.125**2)[:,None,None]
        score=np.sqrt((res[:,None,:]@np.linalg.inv(mat)@res[:,:,None])[:,0,0])
        mask=(abs(d.mjd-r.mjd)>130)&(d.season!=r.season)&(score<6.)
        ids=np.flatnonzero(mask)
        for i in ids[np.argsort(score[ids])[:5]]:
            other=d.iloc[i]
            rows.append(dict(seed=r.id,other=other.id,s1=r.src,s2=other.src,t1=r.mjd,t2=other.mjd,
                      V1=r.V,V2=other.V,chi=f.chi2,q=el['q'],H=x.V.median()-10*np.log10(el['r']),
                      gap=norm(res[i]),score=score[i],major=np.sqrt(np.linalg.eigvalsh(mat[i])[-1]),
                      epoch=f.epoch,**dict(zip(statecols,f.state))))
        if len(ids):pd.DataFrame(rows).sort_values('score').to_csv(outdir/'predictions.csv',index=False)
    print('bound',n,'matches',len(rows),flush=True)
    if rows:
        a=pd.DataFrame(rows).sort_values('score')
        print(a.iloc[:10,:14].round(3).to_string(index=False),flush=True)
        return a
def main():
    x,_,_,epoch=inputs()
    s=pd.read_csv(p/'constrained.csv')
    d=combine()
    out=p/'mixed'
    out.mkdir(exist_ok=True)
    print(d.groupby(['season','src']).size(),flush=True)
    d.to_csv(out/'objects.csv.gz',index=False)
    z=search(x,s[s.delta<14],d)
    z['epoch']=epoch
    z.to_csv(out/'single.csv.gz',index=False)
    z=z[z.loss<.258].copy()
    z['order']=z.loss+.04*(z.src=='Rubin')+.033*(z.V-22.78).abs().fillna(.2)
    z=z.sort_values('order')
    print('seed count',len(z),z.groupby('src').size(),flush=True)
    searchall(x,d,z,out)
if __name__=='__main__':main()
