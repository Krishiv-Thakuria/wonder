"""Refit alerts on separate nights one at a time, including control offsets."""
from rubin_decadays import *
from sky import lonlat
from decam_angularmodels import proximity,retrieve
offsets=np.array([[0.,0.],[54.,0.],[-54.,0.],[0.,54.],[0.,-54.]])
def test():
    t=pd.read_csv(w/'fits.csv').set_index('trial')
    a=pd.read_csv(w/'alerts.csv.gz')
    d=pd.read_csv(w/'extra.csv.gz')
    q=d[d['repeat']==0].sort_values(['control','scaled'])
    g=Gravity(60600.,61600.)
    rows=[]
    for h in q.itertuples():
        if stop():return
        r=t.loc[h.trial]
        x=a[a.cluster.isin([r.start,r.end])]
        s=vec(h.ra,h.dec)
        # Undo the offset used to select each control. Approximate the tangent
        # basis at the alert, with <0.03 arcsec difference in these fields.
        ra,dec=lonlat(unit(s+offsets[h.control]@basis(s)[:2]/AS))
        f=Fit(np.r_[x.mjd,h.utc],'X05',np.r_[x.ra,ra],np.r_[x.dec,dec],np.r_[x.sig,h.sig],epoch=r.epoch)
        f.g=g
        try:f.solve(r[statecols].to_numpy(float))
        except (ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        H=r.V-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean())
        p=chi2.sf(f.chi2,2*len(f.t)-6)
        valid=p>.001 and el['q']>14 and el['e']<1 and el['r']>27
        rows.append(dict(trial=h.trial,extra=h.measurement_id,control=h.control,sep=h.sep,scaled=h.scaled,
            **el,H=H,p=p,rms=f.rms,epoch=f.epoch,**dict(zip(statecols,f.state)),valid=valid))
        if valid and not h.control:print('extra',h.trial,h.measurement_id,round(H,3),round(f.rms,3),round(p,4),flush=True)
        if len(rows)%25==0:pd.DataFrame(rows).to_csv(w/'refits.csv',index=False)
    y=pd.DataFrame(rows)
    y.to_csv(w/'refits.csv',index=False)
    print(y.groupby('control').valid.agg(['size','sum']),flush=True)
def models():
    a=pd.read_csv(w/'alerts.csv.gz')
    t=pd.read_csv(w/'fits.csv')
    t=t[t.eligible]
    x=a[a.cluster.isin(np.r_[t.start,t.end])].copy()
    x['id']=x.measurement_id
    df=proximity(x,retrieve(x,w/'dr10.csv'))
    df.to_csv(w/'dr10-near.csv',index=False)
    print(df.groupby('cluster').agg(n=('id','size'),closest=('sep','min'),bands=('bands5','max')).round(3))
if __name__=='__main__':test();models()
