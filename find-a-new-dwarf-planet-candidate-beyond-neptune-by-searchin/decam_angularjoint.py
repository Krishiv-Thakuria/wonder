"""Require each extension to agree with a complete multi-hour trail."""
from decam_angularneighbors import *
from orbit import Fit
from sky import elements
def test(p,ex,earlier=1):
    a=pd.read_csv(p/'motion.csv')
    y=pd.read_csv(p/'measure.csv.gz')
    y=timed(y[y.exposure.isin(ex.exposure)],ex).drop_duplicates('measid')
    y['days']=y.mjd-a.mjd.mean()
    b=y[abs(y.days)<10.]
    print(p.name,'base',len(a),'near',len(b),'far',len(y)-len(b),flush=True)
    terms=[(k,s) for k,s in b.groupby('objectid') if abs(s.V.median()-a.V.median())<1.2]
    if len(terms)>1:terms.append(('all',pd.concat([x for _,x in terms])))
    for k,s in terms:
        z=pd.concat([a,s]).sort_values('mjd').reset_index(drop=True)
        if not z.expnum.is_unique:continue
        g=profile(z,nr=580,nv=25)
        if not len(g):continue
        h=g[g.delta<9]
        print('trial',k,len(z),'rms chi',np.round([h.rms.iloc[0],h.chi.iloc[0]],3),'r H',np.round([h.r.min(),h.r.max(),h.H.min(),h.H.max()],3))
        if h.chi.min()>max(4*len(z),128.):continue
        d=y[~y.expnum.isin(z.expnum)].copy()
        if not len(d):continue
        u=predict(h[statecols].to_numpy(),tdb(d.mjd.to_numpy())-h.epoch.iloc[0],observer(d.mjd.to_numpy(),'W84'))[0]
        gap=AS*norm(u-vec(d.ra,d.dec))
        d['gap']=gap.min(axis=0)
        d['state']=gap.argmin(axis=0)
        print('minimum unused',d.nsmallest(3,'gap')[['objectid','days','V','gap']].round(4).to_string(index=False),flush=True)
        d=d[(abs(d.days)>10)&(abs(d.V-a.V.median())<1.1)&(d.gap<60)]
        rows=[]
        for r in d.itertuples():
            data=pd.concat([z,d.loc[[r.Index]]])
            state=h.iloc[r.state]
            f=Fit(data.mjd,'W84',data.ra,data.dec,data.sig,epoch=state.epoch,limits=(55000.,62000.)).solve(state[statecols].to_numpy(float))
            el=elements(f.state)
            rows.append(dict(id=r.objectid,day=r.days,chi=f.chi2,delta=f.chi2-h.chi.min(),rms=f.rms,r=el['r'],a=el['a'],e=el['e'],q=el['q'],H=a.V.median()-10*np.log10(el['r'])))
        if rows:
            c=pd.DataFrame(rows)
            print('additional fits',len(c),'bound',sum(c.e<1),flush=True)
            print(c[c.e<1].nsmallest(4,'chi').round(4).to_string(index=False))
if __name__=='__main__':
    ex=all_visits()
    for p in sorted((singles/'stitch').glob('*_*')):
        if (p/'measure.csv.gz').exists():test(p,ex)
