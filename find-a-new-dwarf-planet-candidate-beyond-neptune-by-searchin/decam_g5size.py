"""Geometry of the W84 detections, a brightness proxy, and albedo sensitivity."""
from decam_g5four import *
from sky import tdb,unit,observer,C,planet

def lighting(f,t):
    ts=tdb(t)
    o=observer(t,'W84')
    u,_,rho=f.evaluate(f.state,ts,o)
    at=ts-rho/C
    helio=o+rho[:,None]*u-planet(at,10)
    phase=np.rad2deg(np.arccos(np.clip(np.sum(unit(helio)*u,axis=1),-1.,1.)))
    return norm(helio),rho,phase

def table(f):
    d=pd.read_csv(packet/'may.csv')
    a=d[['mjd','expnum','mag_auto','magerr_auto']].rename(columns={'mjd':'mid','mag_auto':'VR','magerr_auto':'err'})
    b=pd.read_csv(dest/'late.csv')
    b=b[b.expnum==645698][['mid','expnum','vrmag','vrerr']].rename(columns={'vrmag':'VR','vrerr':'err'})
    q=pd.concat([a,b],ignore_index=True)
    q['r'],q['delta'],q['phase']=lighting(f,q.mid.to_numpy())
    q['reduced']=q.VR-5.*np.log10(q.r*q.delta)
    q['day']=np.floor(q.mid-.6).astype(int)
    q['Hproxy']=q.reduced+.10-.14*q.phase
    return q

def run(save=False):
    x,r=data()
    f=solve(x,r)
    # Formal diagonal-error covariance only. Report separate fits omitting
    # the most obviously suspect detection and entire calendar years.
    rng=np.random.default_rng(21834)
    z=rng.multivariate_normal(f.state,f.cov,4000)
    pars=pd.DataFrame([elements(row) for row in z])
    print('formal percentiles',pars[['a','e','inc','q','r']].quantile([.025,.5,.975]).round(6))
    years=np.array([v.year for v in Time(x.mjd.to_numpy(),format='mjd').datetime])
    for year in sorted(set(years)):
        b=x[years!=year]
        g=solve(b,r)
        y=x[years==year]
        u,cov,_=g.predict(y.mjd.to_numpy(),'W84')
        miss=AS*norm(vec(*u.T)-vec(y.ra,y.dec))
        print('omit',year,'n',len(y),'max error',round(miss.max(),4),'major',
                round(np.sqrt(np.linalg.eigvalsh(cov)[:,1]).max(),4),'a',round(elements(g.state)['a'],5))
    q=table(f)
    print(q.groupby('day')[['VR','r','delta','phase','reduced','Hproxy']].median().round(4))
    a=q.groupby('day').Hproxy.median()
    H=float(a.median())
    rows=[]
    for bias in [-.35,0.,.35]:
        h=H+bias
        scale=1329.*10**(-.2*h)
        limit=(scale/400.)**2
        for albedo in [.04,.06,.085,.14,.20]:
            rows.append(dict(bias=bias,Hproxy=h,albedo=albedo,D=scale/np.sqrt(albedo),p400=limit))
    z=pd.DataFrame(rows)
    print(z.round(4).to_string(index=False))
    if save:
        q.to_csv(dest/'brightness.csv',index=False)
        z.to_csv(dest/'diameter.csv',index=False)
if __name__=='__main__':run('--freeze' in sys.argv)
