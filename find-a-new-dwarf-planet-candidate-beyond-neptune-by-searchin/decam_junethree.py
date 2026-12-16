"""Test putative three season links. Enforce entire isolated tracklets."""
from decam_junemix import *
out=p/'mixed'
def load_data():
    d=pd.read_csv(out/'objects.csv.gz',dtype={'code':str})
    c=pd.read_csv(p/'all_visits.csv').drop_duplicates('expnum').set_index('expnum')
    i=pd.read_csv(p.parent/'combined'/'objects.csv.gz')
    z=slits()
    m=pd.concat([i.assign(objectid=i.id),z],ignore_index=True)
    m['ratio']=m.fwhm/c.reindex(m.expnum).fwhm.to_numpy()
    m=m.drop_duplicates('id').set_index('id')
    d['ratio']=d.id.map(m.ratio)
    d['alias']=d.id.map(m.objectid).fillna(d.id)
    d['group']=d.alias
    use=d.src=='ITF'
    d.loc[use,'group']=d[use].id.str.split('_').str[0]
    a=pd.read_csv(out/'predictions.csv')
    a=a[(a.score<4.)&(a.q>17.)].copy()
    h=d.set_index('id')
    a['key']=[' '.join(sorted([aa,bb])) for aa,bb in zip(a.seed.map(h.group),a.other.map(h.group))]
    a['maxwidth']=np.maximum(a.seed.map(h.ratio).fillna(1.),a.other.map(h.ratio).fillna(1.))
    a['prior']=a.score+.28*np.log1p(a.gap)+.28*(a.V1-a.V2).abs().fillna(1.)+2.2*np.maximum(0.,a.maxwidth-1.34)
    return d,a.sort_values('prior').drop_duplicates('key')
def run(limit=340):
    x,_,_,epoch=inputs()
    d,a=load_data()
    print('choices',len(a),flush=True)
    g=Gravity(54000.,61900.)
    rows=[]
    t,j=np.unique(d.mjd,return_inverse=True)
    first=np.unique(j,return_index=True)[1]
    assert (d.code.to_numpy()[first][j]==d.code.to_numpy()).all()
    o=observer(t,d.iloc[first].code.to_numpy())
    truth=vec(d.ra,d.dec)
    for i,(_,r) in enumerate(a.head(limit).iterrows()):
        if (ROOT/'halt').exists() or (out/'stop').exists():break
        b=d[d.id.isin([r.seed,r.other])]
        h=d[(d.group.isin(b.group)&(d.src=='ITF'))|d.id.isin(b.id)]
        if i%25==0:print('test',i,'ok',len(rows),flush=True)
        try:f=fit(x,h,r,g)
        except (RuntimeError,ValueError,ArithmeticError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if el['e']>=1. or el['q']<15. or f.chi2>33. or f.rms>.23 or norm(f.res).max()>.68:continue
        u,du,rg=f.evaluate(f.state,tdb(t),o)
        edges=basis(u)[:,:2]
        jump=edges@du*AS
        cov=jump@f.cov@jump.swapaxes(1,2)
        mat=cov[j]+np.eye(2)*(d.sig.to_numpy()**2+.13**2)[:,None,None]
        res=(edges[j]@(truth-u[j])[:,:,None])[:,:,0]*AS
        sn=np.sqrt((res[:,None,:]@np.linalg.inv(mat)@res[:,:,None])[:,0,0])
        ok=~d.group.isin(h.group)&(np.min(abs(d.mjd.to_numpy()[:,None]-h.mjd.to_numpy()),axis=1)>.003)
        sn[~ok]=np.inf
        k=sn.argmin()
        quiet=sn.copy()
        quiet[d.season.isin(h.season)]=np.inf
        l=quiet.argmin()
        rows.append(dict(seed=r.seed,other=r.other,width=r.maxwidth,mag1=r.V1,mag2=r.V2,chi=f.chi2,
            rms=f.rms,maxerr=norm(f.res).max(),n=len(h),q=el['q'],r=el['r'],H=x.V.median()-10*np.log10(el['r']),
            inc=el['inc'],nextid=d.id.iat[k],miss=norm(res[k]),score=sn[k],fourth=d.id.iat[l],newscore=quiet[l],
            epoch=f.epoch,**dict(zip(statecols,f.state))))
    if not rows:return
    z=pd.DataFrame(rows).sort_values('score')
    z.to_csv(out/'three.csv',index=False)
    print('survived',len(z),'width under 1.45',sum(z.width<1.45),flush=True)
    print(z.iloc[:10,:18].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run()
