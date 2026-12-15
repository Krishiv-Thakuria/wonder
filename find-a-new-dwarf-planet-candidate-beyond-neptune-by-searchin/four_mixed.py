"""Check cross-pointing fits against all available member and unused dates."""
from four_mosaic import *
from sky import basis,elements
from pathlib import Path
from four_pixels import choose as plan,north_independent

def folder(cap):return mosaic/str(cap)
def audit(cap,i,group,ex):
    w=folder(cap)/f'{i:03d}'
    if (w/'check.csv').exists() or not (w/'orbits.csv').exists():return
    a=pd.read_csv(w/'orbits.csv')
    full=[]
    for tag,p,region in group:
        b=pd.read_csv(p)
        d=(sample(b,ex) if 'gmag' in b.columns else prepare(b[b.ndet==1],ex,wide=True)).dropna(subset=['V'])
        full.append(d[['id','mjd','V','expnum','ra','dec','filter','flags','ndet','raerr','decerr','err','fwhm','seeing','asemi','bsemi']].assign(field=tag))
    b=pd.concat(full,ignore_index=True).drop_duplicates('id').sort_values(['mjd','id']).reset_index(drop=True)
    tree=cKDTree(vec(b.ra,b.dec))
    near=[]
    stats=[]
    visits=[]
    t,ix=np.unique(b.mjd,return_inverse=True)
    pos=vec(b.ra,b.dec)
    for row,r in a.iterrows():
        key=f'{i:03d}-{r.trial}'
        d=b[b.id.isin(r.ids.split())].copy()
        visits.append(d.assign(ref=key))
        g=fit(d,r)
        y,c,_=g.predict(t,site)
        z=vec(*y.T)
        delta=AS*norm(pos-z[ix])
        zscore=delta/np.sqrt(np.linalg.eigvalsh(c)[:,1][ix]+.23**2)
        days=~b.mjd.astype(int).isin(d.mjd.astype(int)).to_numpy()
        nb=set(np.where((delta<2)|(zscore<4.5))[0])
        for v in d.itertuples():
            ids=tree.query_ball_point(vec(v.ra,v.dec),50./AS)
            nb.update(j for j in ids if abs(v.mjd-b.mjd.iat[j])<.12)
        nb.update(np.argsort(delta+1e9*~days)[:2])
        u=b.iloc[sorted(nb)].copy()
        u['sep']=delta[u.index]
        u['z']=zscore[u.index]
        near.append(u.assign(ref=key))
        record=dict(ref=key,group=i,closest=delta[days].min(),zmin=zscore[days].min(),
                    others=sum(days&(delta<2)),**r)
        f,p=weight(g,d)
        print(key,round(g.rms,3),round(p,6),round(r.hold,3),'closest',round(record['closest'],3),'z',round(record['zmin'],3),flush=True)
        stats.append(dict(record,p=p))
    pd.concat(near).to_csv(w/'neighbors.csv',index=False)
    pd.concat(visits).to_csv(w/'members.csv',index=False)
    pd.DataFrame(stats).to_csv(w/'check.csv',index=False)
def weight(g,d,floor=.15):
    u=np.hypot(np.maximum(d.raerr,d.decerr).to_numpy(),floor)
    f=g.__class__(d.mjd,site,d.ra,d.dec,u,epoch=g.epoch,limits=(55000.,61500.)).solve(g.state)
    return f,chi2.sf(f.chi2,2*len(d)-6)
def show(cap,key,index):
    i=int(key.split('-')[0])
    w=folder(cap)/f'{i:03d}'
    a=pd.read_csv(w/'check.csv')
    r=a[a.ref==key].iloc[0]
    d=pd.read_csv(w/'members.csv')
    d=d[d.ref==key].sort_values('mjd')
    print(d[['id','ra','dec','V','filter','err','mjd','flags','expnum']].round(4).to_string(index=False))
    g=fit(d,r)
    a=plan(d,g,key)
    if index is None:return
    u=w/key
    u.mkdir(exist_ok=True)
    a.to_csv(u/'plan.csv',index=False)
    north_independent.w=u
    north_independent.image(list(a.itertuples())[index])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cap',type=int,default=8950)
    p.add_argument('--key')
    p.add_argument('--image',type=int)
    a=p.parse_args()
    if a.key:show(a.cap,a.key,a.image)
    else:
        ex=all_visits()
        for i,(c,group) in enumerate(combinations()):
            if (ROOT/'halt').exists():break
            audit(a.cap,i,group,ex)
