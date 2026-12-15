"""Gravitational solutions and omitted-night checks for the two outermost links."""
from decam_calendar import *
from reflex_plan import forecast as opportunities
from ztf_sparse import seasons
def preserve():
    for k in [327,321,278,259,336]:
        for suffix in ['fit','test']:
            file=home/f'{k}-{suffix}.csv'
            if file.exists():(archive/file.name).write_bytes(file.read_bytes())
def check(plan=False):
    for key,y in cases():
        z=pd.read_csv(archive/f'{key}-fit.csv')
        a=z[(z.rms<.31)&(z.rel<1)]
        print(key,'possible',len(z),'retained',len(a),flush=True)
        if not len(a):continue
        b=pd.read_csv(archive/f'{key}-test.csv')
        for r in (1.,3.,8.):
            print('within',r,b[b.miss<r].groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
        for row in b[(b.control==0)&(b.miss<8)&b.separate].itertuples():
            w=z.loc[row.trial]
            names=['mjd','ra','dec','id','expnum','V','filter']
            x=pd.concat([y[names],pd.DataFrame([w[names].to_dict(),{k:getattr(row,k) for k in names}])],ignore_index=True).sort_values('mjd')
            print(key,'trial',row.trial,flush=True)
            x['night']=(x.mjd-.59).astype(int)
            g=fit(x,w)
            e=elements(g.state)
            predicted_v=x.V.median()
            print('V,Hproxy',predicted_v,predicted_v-5*np.log10(e['r']*(e['r']-1)),'seasons',seasons(x.mjd,x.ra.mean()).nunique(),flush=True)
            print(x[['night','id','ra','dec','mjd','V','filter']].round(6).to_string(index=False),flush=True)
            g.report()
            for k,t in x.groupby('night'):
                a=x[x.night!=k]
                try:
                    f=fit(a,w)
                    xy,cov,_=f.predict(t.mjd.to_numpy(),'W84')
                    delta=AS*norm(vec(*xy.T)-vec(t.ra,t.dec))
                    print(k,'omit error, major, e',np.round([max(delta),np.sqrt(np.max(np.linalg.eigvalsh(cov))),elements(f.state)['e']],4),flush=True)
                except (np.linalg.LinAlgError,ValueError):print(k,'ill-conditioned')
            if plan:
                d=opportunities(x.assign(code='W84'),g,all_visits())
                d.to_csv(home/f'{key}-plan.csv',index=False)
                print('visits',len(d),d.mid.astype(int).nunique(),flush=True)
                print(d.groupby(d.mid.astype(int),sort=False).head(1).head(7)[['expnum','filter','margin','mid','sigma','ra0','dec0','sep']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args()
    if args.freeze:preserve()
    check(args.freeze)
