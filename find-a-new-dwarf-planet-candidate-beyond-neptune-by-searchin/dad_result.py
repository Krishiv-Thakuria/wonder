"""Re-score all 73 screened links with full gravity. Separate foreground matches."""
from dad_validate import *
from orbit import Fit
from pathlib import Path
from sky import lonlat

out=Path('measurements')


def freeze():
    w=base/'focus70'
    a=pd.read_csv(w/'links.csv.gz')
    s=pd.read_csv(w/'sample.csv.gz',dtype={'name':str,'code':str},low_memory=False)
    tab,m=packets(w,s,np.unique(a[['i','j','k']]))
    m['group']=-1
    for i,ix in tab.items():m.loc[ix,'group']=i
    m['V']=s.mag.values[m.group]
    assert (m.group>=0).all()
    for k,d in [('obs',m),('seeds',a),('skybot',pd.read_csv(w/'skybot.csv')),('queries',pd.read_csv(w/'queries.csv'))]:
        d.to_csv(out/f'dad-focus-{k}.csv',index=False)
    z=pd.read_csv(w/'accepted.csv.gz')
    v=pd.read_csv(w/'details.csv')
    v['seed']=z.seed.values[v.seed]
    v.to_csv(out/'dad-focus-fourth.csv',index=False)


def solve(d,r,exclude=None):
    select=np.ones(len(d),dtype=bool) if exclude is None else (d.group!=exclude).values
    code=d.code.values.astype('S3')
    times=tdb(d.mjd.values)
    sig=np.where(d.code.isin(['W84','F51','F52','X05','T09','568']),.18,.30)
    f=Fit(d.mjd.values[select],code[select],d.ra.values[select],d.dec.values[select],sig[select],
          epoch=r.epoch,limits=(times.min(),times.max()))
    return f.solve(r[cols].to_numpy(dtype=float))


def check():
    m=pd.read_csv(out/'dad-focus-obs.csv',dtype={'name':str,'code':str})
    a=pd.read_csv(out/'dad-focus-seeds.csv')
    q=pd.read_csv(out/'dad-focus-queries.csv')
    y=pd.read_csv(out/'dad-focus-skybot.csv')
    match=set(y[(y.offset<.5)&(y.delta<.3)].movid)
    print('seeds',len(a),'visits',m.group.nunique(),'observations',len(m),flush=True)
    cases=[]
    for i,r in a.iterrows():
        group=[int(r[k]) for k in ('i','j','k')]
        d=m[m.group.isin(group)]
        g=d.drop_duplicates('group')
        assert len(g)==3
        f=solve(d,r)
        e=elements(f.state)
        h=g.V.median()-10*np.log10(e['r'])
        worst=max(norm(f.res))
        if not (f.rms<.5 and worst<1.4 and e['a']>0 and e['q']>8 and e['r']>29 and h<=6.85):continue
        dad=set(g.name[g.id.str.startswith('D')])
        assert dad and dad<=set(q.movid)
        cases.append(dict(seed=i,dad=' '.join(sorted(dad)),foreground=bool(dad&match),
                n=len(d),H=h,rms=f.rms,worst=worst,chi2=f.chi2,dof=2*len(d)-6,**e,epoch=r.epoch,**dict(zip(cols,f.state))))
    z=pd.DataFrame(cases)
    print('retained',len(z),'min H',z.H.min(),'DAD',z.dad.nunique(),'matched',z.foreground.sum(),'groups',len(match),flush=True)
    print('extra',pd.read_csv(out/'dad-focus-fourth.csv').merge(z[['seed','dad','foreground']]).to_string(index=False))
    for i in z.seed[~z.foreground]:
        r=a.iloc[i]
        d=m[m.group.isin(r[['i','j','k']].values)]
        print(z[z.seed==i][['seed','dad','H','r','q','inc','rms','worst','chi2','dof']].round(4).to_string(index=False),flush=True)
        for key,u in d.groupby('group'):
            try:
                f=solve(d,r,key)
                pos,cov,rho=f.predict(u.mjd.values,u.code.values.astype('S3'))
                err=AS*norm(vec(*pos.T)-vec(u.ra,u.dec))
                sig=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
                print('omitted',u.name.iloc[0],'training rms',round(f.rms,3),'a',round(elements(f.state)['a'],2),
                     'held error',np.round(err,2),'major sigma',np.round(sig,2),flush=True)
            except (ValueError,np.linalg.LinAlgError) as exc:print('unstable',exc)
    return z


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    z=check()
    if (base/'focus70').exists():z.to_csv(base/'focus70'/'dop.csv',index=False)
