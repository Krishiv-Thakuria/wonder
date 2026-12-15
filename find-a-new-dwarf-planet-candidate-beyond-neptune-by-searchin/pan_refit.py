"""Remove epochs incompatible with PS1 means before fitting individual measurements."""
import argparse
from pan_exact import retrieve,out,pd,np,site,Fit,AS,norm,vec,states,colors,elements,Path
from ztf_sparse import seasons
from pan_search import model
from sky import basis
from astropy.time import Time

saved=Path('measurements')


def expand(p,d):
    t=d.rename(columns={'obsTime':'mjd'}).sort_values('mjd').reset_index(drop=True)
    t['mean_mjd']=t.objID.map(p.set_index('objID').mjd)
    assert t.mean_mjd.notna().all() and t.detectID.is_unique
    # This cut depends on catalog timestamps, never on orbit residuals.
    t['used']=abs(t.mjd-t.mean_mjd)<.20
    t['V']=8.90-2.5*np.log10(np.where(t.psfFlux>0,t.psfFlux,np.nan))+colors[t.filterID.to_numpy()-1]
    return t


def solve(s,p,d,*,convert_time=False):
    """Keep the original time convention when replaying legacy image plans."""
    t=expand(p,d)
    x=t[t.used].copy()
    # Group membership is evaluated in the archive time scale.
    # PS1 Detection.obsTime is mid-exposure TAI. Orbit input is UTC.
    if convert_time:
        x['obsTime']=x.mjd
        x['mjd']=Time(x.obsTime.to_numpy(),format='mjd',scale='tai').utc.mjd
    assert set(x.objID)==set(p.objID)
    print('measured',len(t),'retained',len(x),'different day',len(t)-len(x),'unique visits',x.mjd.nunique(),flush=True)
    tm=x.mjd.to_numpy()
    limits=(min(tm)-1,max(tm)+1)
    def fit(y,state):
        return Fit(y.mjd.values,site,y.ra.values,y.dec.values,.12,epoch=s.epoch,limits=limits).solve(state)
    st=s[states].values.astype(float)
    f=fit(x,st)
    e=elements(f.state)
    x['residual']=norm(f.res)
    print('rms',round(f.rms,5),'r',round(e['r'],2),'a',round(e['a'],2),'i',round(e['inc'],2),'q',round(e['q'],2),flush=True)
    x['night']=x.mjd.astype(int)
    x['season']=seasons(tm,x.ra.iloc[0])
    for key in ['night','season']:
        for k,q in x.groupby(key):
            train=x[x[key]!=k]
            g=fit(train,st)
            pos,cov,_=g.predict(q.mjd.values,site)
            sig=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
            dist=AS*norm(vec(*pos.T)-vec(q.ra,q.dec))
            x.loc[q.index,key+'_error']=dist
            x.loc[q.index,key+'_sigma']=sig
        print(key,x[key].nunique(),'errors',x[key+'_error'].quantile([.5,1]).round(4).to_list())
    # The within-visit baseline determines whether the PS1 group actually moves.
    pairs=[]
    for id,q in x.groupby('objID'):
        b=q.iloc[-1]
        a=q.iloc[0]
        if b.mjd-a.mjd<.003:continue
        u=vec(a.ra,a.dec)
        obs=AS*(vec(b.ra,b.dec)-u)@basis(u)[:2].T
        # Compare to the trajectory fitted without this entire night.
        g=fit(x[x.night!=a.night],st)
        pos=g.predict(np.array([a.mjd,b.mjd]),site)[0]
        pred=AS*(vec(*pos[1])-vec(*pos[0]))@basis(u)[:2].T
        pairs.append(dict(objID=id,minutes=(b.mjd-a.mjd)*1440,observed=norm(obs),predicted=norm(pred),
                          along=obs@pred/norm(pred),miss=norm(obs-pred)))
    b=pd.DataFrame(pairs)
    if len(b):
        print('internal pairs',len(b),'forward',sum(b.along>0),'median displacement',round(b.observed.median(),4),
              'median difference',round(b.miss.median(),4),'stationary worse',sum(b.observed>b.miss))
    print('by season',x.groupby('season').agg(dict(mjd=['min','max','size'],residual='max',night_error='max',season_error='max')).round(4).to_string(),flush=True)
    return t,x,b,f


def run(i,k=0,live=False,base=out):
    tag='pan-'+str(i)+'-'+str(k)
    if live:
        s,p,d=retrieve(i,k,base)
        p=p.reset_index()
        w=base/f'{i:03d}'
        p.to_csv(w/(tag+'-means.csv'),index=False)
        d.to_csv(w/(tag+'-detections.csv'),index=False)
        pd.DataFrame([s]).to_csv(w/(tag+'-state.csv'),index=False)
    else:
        w=saved
        p=pd.read_csv(w/(tag+'-means.csv'))
        d=pd.read_csv(w/(tag+'-detections.csv'))
        s=pd.read_csv(w/(tag+'-state.csv')).iloc[0]
    print('tile',i,'mean orbit',s.r,'nearest',s.nearest,'refit',flush=True)
    t,x,b,f=solve(s,p,d,convert_time=True)
    if live:
        x.to_csv(w/(tag+'-dates.csv'),index=False)
        b.to_csv(w/(tag+'-motion.csv'),index=False)
    else:
        y=pd.read_csv(w/(tag+'-dates.csv'))
        assert (x.detectID.to_numpy()==y.detectID.to_numpy()).all()
        assert np.max(abs(x.season_error.to_numpy()-y.season_error.to_numpy()))<.006
    return t,x,b,f


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('--row',type=int,default=0)
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    run(a.tile,a.row,a.live)
