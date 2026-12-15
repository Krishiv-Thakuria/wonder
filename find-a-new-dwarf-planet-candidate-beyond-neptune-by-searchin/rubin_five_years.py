"""Use a single archival point to test the other seasons for 2025 NL192."""
from rubin_prior import *
from orbit import Fit
def trial(label='2025 NL192',freeze=False):
    tag=label.split()[-1]
    w,a=sources()
    earlier=w[w.designation==label]
    pub=a[a.designation==label]
    print('published archival',len(earlier),'Rubin',len(pub))
    raw,follow,b=next(u for u in (load(i,k,'',False) for i,k in groups+known) if u[2]['name']==label)
    base,fit=baseline(label)
    t=to_obs(raw)
    print('catalog',len(t),'span',np.ptp(t['mjd']),'follow-up',len(follow),'shared',sum(follow.measurement_id.isin(pub.diaSourceId)))
    print('updated',len(base),'span',np.ptp(base['mjd']),'rms',fit.rms,flush=True)
    path=saved/f'{tag}-cones.csv.gz'
    if freeze:cached(label).to_csv(path,index=False,compression={'method':'gzip','mtime':0})
    d=pd.read_csv(path)
    n,l,worst,j,g,y=predict(label,d)[0]
    y=y.sort_values('mid')
    if len(earlier):
        print('already in earlier catalog',y.exposure.apply(lambda e:any(e.startswith(s) for s in earlier.exposure)).to_list())
    print('base prediction',offsets(fit,ground(y)))
    old=to_obs(follow[follow.measurement_id.isin(pub.diaSourceId)])
    trained=np.r_[t,old]
    train=solve(trained,fit.state,fit.epoch)
    print('catalog and shared Rubin',len(trained),offsets(train,ground(y)))
    obs=np.r_[base,ground(y)]
    assert len(np.unique(obs['mjd']))==len(obs)
    first=solve(np.r_[base,ground(y.iloc[:1])],fit.state,fit.epoch)
    print('trained on first W84 alone with later arc',offsets(first,ground(y.iloc[1:])))
    print('joint',len(obs),np.ptp(obs['mjd']),'RMS',g.rms,'worst',max(norm(g.res)),elements(g.state))
    date=obs['mjd'].astype(int)
    years=np.array([u.year for u in Time(obs['mjd'],format='mjd').datetime])
    result=pd.DataFrame(dict(mjd=obs['mjd'],code=np.char.decode(obs['code']),ra=obs['ra'],dec=obs['dec'],year=years,residual=norm(g.res)))
    for yr in sorted(set(years)):
        mask=years==yr
        for equal in [0,1]:
            x=obs[~mask]
            k,i,c=np.unique(date[~mask],return_inverse=True,return_counts=True)
            sig=np.where(x['code']==b'X05',.15,.20)*np.sqrt(c[i] if equal else 1.)
            f=Fit(x['mjd'],x['code'],x['ra'],x['dec'],sig,epoch=g.epoch,limits=(55000.,61500.)).solve(g.state)
            miss,err=offsets(f,obs[mask])
            result.loc[mask,'equal_nights' if equal else 'omitted']=miss
            print('omit',yr,sum(mask),'equal',equal,'max',miss.max(),'sigma',err.max())
    if freeze:
        result.to_csv(saved/f'{tag}-years.csv',index=False)
        y.to_csv(saved/f'{tag}-matches.csv',index=False)
        pd.DataFrame([dict(name=label,epoch=g.epoch,**dict(zip(cols,g.state)))]).to_csv(saved/f'{tag}-state.csv',index=False)
        pd.DataFrame(g.cov,columns=cols).to_csv(saved/f'{tag}-cov.csv',index=False)
    else:
        u=pd.read_csv(saved/f'{tag}-years.csv')
        for col in ['residual','omitted','equal_nights']:np.testing.assert_allclose(result[col],u[col],atol=.002)
    return obs,g
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--name',default='2025 NL192')
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args()
    trial(args.name,args.freeze)
