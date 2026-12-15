"""Check competing associations of the June 2013 DECam track with singletons."""
from decam_recover import *
from pathlib import Path
saved=Path('measurements')/'galactic2013'
def freeze():
    saved.mkdir(exist_ok=True,parents=True)
    a=pd.read_csv(target/'two-years.csv.gz')
    b=pd.read_csv(target/'extra.csv')
    b.to_csv(saved/'predictions.csv',index=False)
    row=b[(b.control==0)&(b.gapdays>130)]
    a.loc[row.trial.unique()].to_csv(saved/'starts.csv',index_label='trial')
    for k in ['points','windows']:
        (saved/(k+'.csv')).write_bytes((target/(k+'.csv')).read_bytes())
    for k in ['selected','data','motion']:
        (saved/(k+'.csv')).write_bytes((folder/(k+'.csv')).read_bytes())
def initial():
    d=pd.read_csv(saved/'points.csv')
    m=pd.read_csv(saved/'motion.csv')
    q=m[m.margin<2.75]
    print('sets, nights, compatible, nearby, bright allowed',len(m),m.night.nunique(),len(q),sum(q.prior<20),sum((q.prior>20)&(q.loH<6.1)))
    assert set(d.id)==set(' '.join(m[m.id.isin([16,146])].ids).split())
    u=m.loc[16]
    print('MPC screen now',Catalog().near(u.mjd,'W84',u.ra,u.dec))
    x=arc(d)
    s,l,rms,lo,hi=x.grid(1700,31)
    print('arc',len(d),d.mjd.min(),d.mjd.max(),d.V.median(),rms,lo,hi,flush=True)
    b=pd.read_csv(saved/'predictions.csv')
    for radius in [.5,1.,2.,4.]:
        q=b[(b.sep<radius)&(abs(b.V-22.8)<1.15)]
        print(radius,q.groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
    # Predict each night from the other at grid admissible states, without choosing a distance from both nights.
    for night in sorted(set(d.mjd.astype(int))):
        hide=d.mjd.astype(int)==night
        st,e,_=cloud(d[~hide],.15,13)
        y=d[hide]
        u=predict(st,tdb(y.mjd.to_numpy())-e,observer(y.mjd.to_numpy(),'W84'))[0]
        off=AS*norm(u-vec(y.ra,y.dec))
        print('held out',night,'n',len(y),'orbits',len(st),'rms percentiles',
              np.percentile(np.sqrt((off**2).mean(axis=1)),[0,25,50,75,100]),flush=True)
    return d,b
def correct(q,s,epoch):
    # 0.12 arcsec per coordinate plus a 0.06 arcsec nightly floor on a mean.
    # Inflate each diagonal element conservatively instead of fitting plate biases.
    count=q.groupby(q.mjd.astype(int)).mjd.transform('size').to_numpy()
    w=np.sqrt(.12**2+.06**2*count)
    return Fit(q.mjd,'W84',q.ra,q.dec,w,epoch=epoch,limits=(56452,59010)).solve(s)
def forecast(f,q):
    y,cov,rho=f.predict(q.mjd.to_numpy(),'W84')
    gap=AS*norm(vec(*y.T)-vec(q.ra,q.dec))
    return gap.max(),np.sqrt(np.linalg.eigvalsh(cov).max())
def inspect():
    d,h=initial()
    a=pd.read_csv(saved/'starts.csv').set_index('trial')
    results=[]
    for t in h[(h.control==0)&(h.gapdays>130)].sort_values('sep').itertuples():
        z=a.loc[t.trial]
        state=z[cols].to_numpy(float)
        names=['id','mjd','ra','dec','V','filter','expnum']
        q=pd.concat([d[names],pd.DataFrame([z[names].to_dict(),{k:getattr(t,k) for k in names}])],ignore_index=True)
        f=correct(q,state,z.epoch)
        e=elements(f.state)
        mag=d.V.median()-5*np.log10(e['r']*(e['r']-1))
        row=dict(trial=t.trial,sep=t.sep,rms=f.rms,worst=norm(f.res).max(),H=mag,deltaV=max(abs(z.V-d.V.median()),abs(t.V-d.V.median())),
                 t1=z.mjd,t2=t.mjd,epoch=z.epoch,**e,**dict(zip(cols,f.state)))
        for n,k in enumerate([24,23]):
            test=q.index==k
            g=correct(q[~test],state,z.epoch)
            row['miss'+str(n)],row['major'+str(n)]=forecast(g,q[test])
        results.append(row)
        print('trial',t.trial,'rms r H dV miss',np.round([row[k] for k in ['rms','r','H','deltaV','miss0','miss1']],4),flush=True)
    a=pd.DataFrame(results)
    print(a[['trial','t1','t2','r','H','deltaV','rms','worst','miss0','major0','miss1','major1']].round(3).to_string(index=False))
    return a
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze()
    a=inspect()
    if args.freeze:a.to_csv(saved/'corrected.csv',index=False)
    else:
        expected=pd.read_csv(saved/'corrected.csv')
        assert list(a.trial)==list(expected.trial)
        np.testing.assert_allclose(a[['rms','r','H']],expected[['rms','r','H']],rtol=2.e-4,atol=.0001)
        np.testing.assert_allclose(a[['miss0','miss1']],expected[['miss0','miss1']],rtol=.004,atol=.03)
