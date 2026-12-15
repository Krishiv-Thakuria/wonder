"""Cross-predict calendar years, observing sites and the distant discovery epoch."""
from four_to128_check import *
from four_to128_pan import check as stationary
def model(o,z,mask,state=None,alpha=0.,report=False):
    b=o[mask]
    t=b['utc'].values
    k,ix,n=np.unique(t.astype(int),return_inverse=True,return_counts=True)
    sigma=.17*np.sqrt(1.+alpha*(n[ix]-1.))
    f=Fit(t,b.code,b.ra,b.dec,sigma,epoch=z.epoch,limits=(55000.,61500.))
    f.solve(z[cols].to_numpy(float) if state is None else state)
    rd,c,_=f.predict(o.utc.to_numpy(),o.code.to_numpy())
    dev=AS*norm(vec(*rd.T)-vec(o.ra,o.dec))
    sig=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    if report:
        e=elements(f.state)
        print('points',sum(mask),'site',b.code.value_counts().to_dict(),'days',np.ptp(t),'nights',len(k),'RMS',f.rms,
              'max',max(dev[mask]),'r',e['r'],'q',e['q'],'a',e['a'],'inc',e['inc'],flush=True)
    return f,dev,sig

def run(freeze=False,partial=False):
    old,z=known()
    d0=pd.read_csv(dest/'TO128-matches.csv')
    if freeze or partial:v=matches()
    else:v=pd.read_csv(dest/'TO128-field.csv.gz')
    if freeze:
        assert len(list((ROOT/'TO128').glob('*.matched')))==25
        v.to_csv(dest/'TO128-field.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    d=select(v)
    assert d.expnum.is_unique and d.measid.is_unique
    print('W84',len(d),d.mid.astype(int).nunique(),'nights',d['filter'].value_counts().to_dict())
    wide=v[(v.distance<4.5)&(abs(v['diff'])<1.)&(v['flags']<4)&(v.magerr_auto<.22)&(v.sep<5.)]
    print('excluded shape',wide[~wide.measid.isin(d.measid)][['expnum','fwhm','sep','diff']].round(4).to_dict('records'))
    reject=stationary(freeze)
    # Compare both endpoints separately against the intervening observations.
    core=d[d.mid>=57400]
    core_fit=combine(old,core,z,'mid')
    u=d[d.mid<57400]
    print('before isolated dates',u.expnum.tolist(),predict(core_fit,u,'mid'))
    if reject:
        mixed=combine(old,d,z,'mid')
        print('including stationary sources',mixed.rms,'joint max',max(norm(mixed.res)))
    d=d[~d.expnum.isin(reject)].copy()
    print('retained',len(d),d.mid.astype(int).nunique(),'nights')
    w=d[['mid','ra','dec','expnum','measid','mag_auto','objectid']].rename(columns={'mid':'utc','mag_auto':'mag'}).copy()
    w['code']='W84'
    b=old.rename(columns={'mjd':'utc'})
    o=pd.concat([w,b],ignore_index=True).sort_values('utc').reset_index(drop=True)
    assert o.utc.is_unique
    o['year']=[v.year for v in Time(o.utc.to_numpy(),format='mjd').datetime]
    p=(o.code=='W84').to_numpy()
    base=(o.code!='W84').to_numpy()
    six=o.objectid.isin(d0.id).to_numpy()
    assert sum(six)==int(sum(d0.ndet))
    for name,k in [('original',base),('first',base|(o.expnum==714648)),('initial_six',base|six)]:
        a,miss,sig=model(o,z,k)
        o[name]=miss
        print(name,'train',sum(k),'remaining W84',sum(p&~k),'maximum',miss[p&~k].max(),'max sigma',sig[p&~k].max(),flush=True)
    g,err,unc=model(o,z,np.ones(len(o),bool),report=True)
    o['residual']=err
    print('worst',o.iloc[int(err.argmax())][['utc','code','mag','residual']].to_dict())
    for yr in sorted(set(o.year)):
        test=(o.year==yr).to_numpy()
        for alpha in [0.,1.]:
            # Initialize from the catalog state. Below we also fit W84 from scratch.
            f,miss,sig=model(o,z,~test,alpha=alpha)
            col='night' if alpha else 'omit'
            o.loc[test,col]=miss[test]
            o.loc[test,col+'_sigma']=sig[test]
            print('predict',yr,'count',sum(test),'equal night',bool(alpha),'median',np.median(miss[test]),
                  'max',max(miss[test]),'formal max',max(sig[test]),'training RMS',f.rms,flush=True)
    for code in ['T09','X05']:
        test=(o.code==code).to_numpy()
        a,miss,sig=model(o,z,~test)
        print('omit site',code,'max',max(miss[test]),'median',np.median(miss[test]),'formal max',max(sig[test]))
        o.loc[test,'omit_site']=miss[test]
    # Independently initialize a fit from only W84 positions and an estimated
    # distance. This also checks the dependence on the catalog starting state.
    seed=Fit(o.loc[p,'utc'],o.loc[p,'code'],o.loc[p,'ra'],o.loc[p,'dec'],.17,epoch=z.epoch)
    for start in [30.,35.,40.]:
        a,miss,sig=model(o,z,p,state=seed.initial(start))
        print('W84-only from',start,'fit',a.rms,'max in 2026',max(miss[base]),'median',np.median(miss[base]),'a',elements(a.state)['a'],flush=True)
    reliable=p&(o.year.values>=2016)
    ss=Fit(o.loc[reliable,'utc'],o.loc[reliable,'code'],o.loc[reliable,'ra'],o.loc[reliable,'dec'],.17,epoch=z.epoch)
    alt,miss,sig=model(o,z,reliable,state=ss.initial(35.))
    print('2016-18 only',alt.rms,'max in 2026',max(miss[base]),'median',np.median(miss[base]),'2015 error',miss[o.year==2015])
    bad=int(np.argmax(err))
    mask=np.arange(len(o))!=bad
    f,miss,sig=model(o,z,mask)
    print('omit worst',o.code.iloc[bad],miss[bad],'others rms',f.rms,'max on W84',max(miss[p]),'a',elements(f.state)['a'])
    print('approximate H from W84',np.median(d['diff'])+22.44-10*np.log10(elements(g.state)['r']))
    for year,x in d.groupby([t.year for t in Time(d.mid.to_numpy(),format='mjd').datetime]):
        print(year,'exposures',x.expnum.tolist())
    earlier,later=sources()
    print('Cerati overlap by designation',sum(earlier.designation==label),sum(later.designation==label))
    if freeze:
        o.to_csv(dest/'TO128-observations.csv',index=False)
        pd.DataFrame([dict(epoch=g.epoch,**dict(zip(cols,g.state)))]).to_csv(dest/'TO128-solution.csv',index=False)
        pd.DataFrame(g.cov,columns=cols).to_csv(dest/'TO128-cov.csv',index=False)
    elif not partial:
        check=pd.read_csv(dest/'TO128-observations.csv')
        for key in ['original','initial_six','residual','omit','night','omit_site']:
            np.testing.assert_allclose(o[key],check[key],atol=.003,equal_nan=True)
    return o,g
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    run(a.freeze,a.partial)
