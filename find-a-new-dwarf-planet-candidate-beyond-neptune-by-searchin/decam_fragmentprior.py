"""Test groups of prior unattributed observations by both direction and rate."""
from decam_fragmentomit import *
def test_prior(p):
    s=pd.read_csv(p/'family.csv')
    z=s[statecols].to_numpy()
    x=pd.read_csv(p/'motion.csv')
    d=pd.read_csv(p/'itf.csv')
    d['night']=(d.mjd-.6).astype(int)
    rows=[]
    for (name,code,n),a in d.groupby(['name','code','night']):
        if len(a)<2 or np.ptp(a.mjd.to_numpy())<.002 or abs(n-s.epoch.iloc[0])<140:continue
        a=a.drop_duplicates('mjd').sort_values('mjd')
        if len(a)<2:continue
        t=a.mjd.to_numpy()
        v=vec(a.ra,a.dec)
        est=predict(z,tdb(t)-s.epoch.iloc[0],observer(t,code))[0]
        residual=AS*(est-v)
        bias=residual.mean(axis=1)
        gap=norm(bias)
        rms=np.sqrt(np.mean(norm(residual-bias[:,None,:])**2,axis=1))
        k=np.argmin(rms*rms+(gap/160.)**2)
        if rms[k]>.95 or gap[k]>190:continue
        dt=np.ptp(t)
        rows.append(dict(name=name.strip(),code=code,night=n,n=len(a),h=24*dt,V=a.mag.median(),gap=gap[k],rms=rms[k],k=k))
    if not rows:return
    b=pd.DataFrame(rows)
    b['figure']=b.rms+.12*np.log1p(b.gap)-.07*np.log(b.n)
    print(p.parent.parent.name,p.parent.name,'admitted',len(b),'groups',b.name.nunique(),flush=True)
    print(b.nsmallest(6,'figure').round(4).to_string(index=False),flush=True)
    fits=[]
    for j,r in b.sort_values('figure').head(42).iterrows():
        if (ROOT/'halt').exists():raise SystemExit
        a=d[(d.name.str.strip()==r['name'])&(d.code==r.code)&(d.night==r.night)].drop_duplicates('mjd')
        y=pd.concat([x.assign(code='W84'),a.assign(sig=.27)])
        f=Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,y.sig,epoch=s.epoch.iloc[0])
        try:f.solve(z[r.k])
        except (np.linalg.LinAlgError,ValueError):continue
        e=elements(f.state)
        err=norm(f.res)
        fits.append(dict(j=j,chi=f.chi2,e=e['e'],r=e['r'],q=e['q'],a=e['a'],base=err[:len(x)].max(),extra=err[len(x):].max(),total=f.rms,**dict(zip(statecols,f.state))))
    if not fits:return
    g=b.join(pd.DataFrame(fits).set_index('j'),how='inner')
    g.to_csv(p/'priorfits.csv',index=False)
    print('bound',sum(g.e<1),'consistent',sum((g.e<1)&(g.extra<.8)&(g.base<.8)),flush=True)
    print(g[g.e<1].nsmallest(5,'extra').iloc[:,:18].round(4).to_string(index=False),flush=True)
    return g
if __name__=='__main__':
    for f in sorted(store.glob('*/track-*/long/itf.csv')):
        if f.stat().st_size>20 and not (f.parent/'priorfits.csv').exists():test_prior(f.parent)
