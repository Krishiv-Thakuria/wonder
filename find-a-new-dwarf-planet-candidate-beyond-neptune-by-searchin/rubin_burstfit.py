"""Check all distinct triples of rapid Rubin bursts, including their neighbours."""
from rubin_shortbins import *
from rubin_singlearc import geometry
from rubin_singlefine import profile,statecols,predict,elements,Catalog

def prepare(q):
    a=pd.read_csv(q/'input.csv.gz')
    z=np.vstack([np.load(f)['z'] for f in sorted((q/'between').glob('*.npz'))])
    z=z[np.argsort(z[:,6])]
    i=z[:,:3].astype(int)
    v=a.V.to_numpy()
    key=np.c_[a.night.to_numpy()[i],np.round(a.ra.to_numpy()[i]*330),np.round(a.dec.to_numpy()[i]*330)]
    _,j=np.unique(key,axis=0,return_index=True)
    h=np.median(v[i[j]],axis=1)-10*np.log10(z[j,5])
    z=z[j[np.argsort(h)]]
    print(q.name,len(a),'unique',len(z),'triples',flush=True)
    return a,z

def fit(q):
    a,z=prepare(q)
    b=pd.read_csv(q/'bins.csv.gz')
    b=b[b.tight].reset_index(drop=True)
    t,u,o,v=geometry(b)
    n=b.night.to_numpy()
    tree=cKDTree(u)
    sig=b.sig.to_numpy()
    output=[];used=set()
    cat=Catalog()
    for j,row in enumerate(z):
        if stop() or (q/'stop').exists():return
        if j%300==0:print(j,len(output),time.ctime(),flush=True)
        x=a.iloc[row[:3].astype(int)]
        lo,hi=row[3:5]
        bound=(max(27.,lo*.973),min(385.,hi*1.027))
        if bound[1]<=bound[0]:continue
        r=profile(x,nr=94,nv=9,site='X05',bounds=bound)
        if not len(r) or r.chi.iat[0]>35.:continue
        y=r[r.delta<14.]
        if y.H.min()>6.38:continue
        # Collect other observations on the same three nights. A second scan
        # can test other nights without using them to improve this profile.
        near=np.unique(np.concatenate([tree.query_ball_point(vec(w.ra,w.dec),28./AS) for w in x.itertuples()]).astype(int))
        near=near[np.isin(n[near],x.night)&(abs(v[near]-x.V.median())<1.12)]
        if len(near)<4:continue
        ii=near
        for _ in range(2):
            use=y.iloc[np.unique(np.r_[0:1,np.linspace(0,len(y)-1,min(45,len(y)),dtype=int)])]
            sky=predict(use[statecols].to_numpy(),t[near]-use.epoch.iat[0],o[near])[0]
            res=AS*norm(sky-u[near])/np.hypot(.097,sig[near])
            take=res<3.45
            score=np.sum(take*(.5+np.exp(-res**2/12.)),axis=1)
            k=score.argmax()
            ii=near[take[k]]
            if len(ii)<4 or len(np.unique(n[ii]))<3:break
            if tuple(ii) in used:break
            if _==1:break
            r=profile(b.iloc[ii],nr=145,nv=11,site='X05',bounds=bound)
            if not len(r):break
            y=r[r.delta<12.]
        if len(ii)<4 or len(np.unique(n[ii]))<3 or tuple(ii) in used:continue
        used.add(tuple(ii))
        x=b.iloc[ii]
        r=profile(x,nr=321,nv=21,site='X05',bounds=bound)
        if not len(r):continue
        s=r[r.delta<12]
        y=s.iloc[0]
        if s.H.min()>6.39 or y.chi>18+len(ii)*4:continue
        name,sep=cat.near(x.mjd.iat[0],'X05',x.ra.iat[0],x.dec.iat[0],1)[0]
        h=elements(y[statecols].to_numpy(float))
        item=dict(trial=j,N=len(ii),members=x.n.sum(),days=np.ptp(x.mjd),r=y.r,q=h['q'],chi=y.chi,rms=y.rms,
             V=x.V.median(),H=y.H,Hmin=s.H.min(),prior=name,near=sep,groups=' '.join(map(str,x.group)),epoch=y.epoch,**y[statecols].to_dict())
        output.append(item)
        if sep>60. and y.H<5.92:print('bright',j,len(ii),round(y.H,3),round(y.r,2),round(y.rms,3),round(sep,2),flush=True)
        if len(output)%30==0:pd.DataFrame(output).to_csv(q/'progress.csv',index=False)
    table=pd.DataFrame(output)
    if len(table):table=table.sort_values('H')
    table.to_csv(q/'fit.csv',index=False)
    print('complete',q.name,len(used),len(table),flush=True)

if __name__=='__main__':
    for b in ['equinox','cosmos']:fit(out/b)
