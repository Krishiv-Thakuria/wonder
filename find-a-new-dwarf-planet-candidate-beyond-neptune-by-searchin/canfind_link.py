"""Integrate and test one new appearance at a time, including other-season predictions."""
from canfind_other import *
from sky import lonlat
color={'g':-.43,'r':.30,'i':.54,'z':.68,'vr':.10}
def prepare(base,vrange=(22.4,24.9)):
    d=pd.read_csv(base/'visits.csv').sort_values('mjd')
    parts=[pd.read_csv(f) for f in sorted(base.glob('other-*.csv.gz'))]
    a=pd.concat([z for z in parts if len(z)]).drop_duplicates('id')
    dt=abs(a.mjd.to_numpy()[:,None]-d.mjd.to_numpy())
    j=np.argmin(dt,axis=1)
    m=d.iloc[j]
    a['mid']=a.mjd+m.exptime.to_numpy()/172800.
    a['night']=(a.mid-.6).astype(int)
    bands=np.array([a[k+'mag']+v for k,v in color.items()])
    a['V']=pd.DataFrame(np.where(bands<30,bands,np.nan)).median(axis=0).to_numpy()
    a['expnum']=m.expnum.to_numpy()
    ok=(np.min(dt,axis=1)<.006+a.deltamjd*.65)&a.V.between(*vrange)
    return a[ok].sort_values('mjd').reset_index(drop=True)
def link(base=base):
    d=prepare(base)
    s=pd.read_csv(base/'family.csv')
    x=pd.read_csv(base/'motion.csv')
    u=predict(s[statecols].to_numpy(),tdb(d.mid.to_numpy())-s.epoch.iloc[0],observer(d.mid.to_numpy(),'W84'))[0]
    v=vec(d.ra,d.dec)
    err=AS*norm(u-v)
    names=[]
    out=base/'links.csv'
    if out.exists():names=pd.read_csv(out).to_dict('records')
    skip={r['id'] for r in names}
    for j,r in d.iterrows():
        if r.id in skip:continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        k=err[:,j].argmin()
        if err[k,j]>180:continue
        fit=Fit(np.r_[x.mjd,r.mid],'W84',np.r_[x.ra,r.ra],np.r_[x.dec,r.dec],np.r_[x.sig,.2],
                epoch=s.epoch.iloc[0],limits=(55000.,61000.))
        try:f=fit.solve(s.iloc[k][statecols].to_numpy(float))
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(f.state)
        row=dict(id=r.id,mjd=r.mid,V=r.V,night=r.night,start=err[k,j],chi=f.chi2,rms=f.rms,p=chi2.sf(f.chi2,len(f.t)*2-6),**e,**dict(zip(statecols,f.state)))
        names.append(row)
    if not names:return
    b=pd.DataFrame(names)
    b.to_csv(out,index=False)
    q=b[(b.e<1)&(b.p>.003)&(b.q>10)]
    print('entries',len(d),'fits',len(b),'pass',len(q),flush=True)
    print(q.nsmallest(6,'chi')[['id','mjd','V','p','chi','r','q','inc','a']].round(3).to_string(index=False))
    if not len(q):return
    u=predict(q[statecols].to_numpy(),tdb(d.mid.to_numpy())-s.epoch.iloc[0],observer(d.mid.to_numpy(),'W84'))[0]
    offsets=AS*norm(u-v)
    gap=abs(q.mjd.to_numpy()[:,None]-d.mid.to_numpy())
    for i,j in zip(*np.where((gap>.45)&(offsets<5.))):
        print('repeat',q.id.iloc[i],d.id.iloc[j],'gap',round(gap[i,j],3),'offset',round(offsets[i,j],3),flush=True)
if __name__=='__main__':link()
