"""Profile predictions for the unused middle image and compare the forced signals."""
from decam_koarc import *
def raw():
    a=pd.read_csv(root/'published.csv')
    a=a[a.site=='W84'].copy()
    a['V']=a.mag+.3
    a['sig']=.37
    return a
def forecast(p=storage):
    a=raw()
    z=pd.read_csv(p/'points.csv')
    d=pd.read_csv(dest/'mosaic.csv').set_index('expnum',drop=False)
    t=d.loc[[452575,452584,452593,453597,453606,453615],'mid'].to_numpy()
    out=[]
    for seed,points in z.groupby('seed'):
        # Also test a model based on the strong last exposure alone.
        for label,y in [('pair',points),('last',points.tail(1))]:
            if label=='last' and seed!=3:continue
            x=pd.concat([a,y],ignore_index=True)
            s=profile(x,nr=1842,nv=69,bounds=(30.,85.))
            if not len(s):continue
            g=s[s.delta<12.]
            u=predict(g[statecols].to_numpy(),tdb(t)-g.epoch.iat[0],observer(t,'W84'))[0]
            best=g.chi.to_numpy().argmin()
            ra,dec=lonlat(u[best])
            spread=AS*norm(u-u[best]).max(axis=0)
            out.append(pd.DataFrame(dict(seed=seed,mode=label,chi=g.chi.min(),r=g.r.iloc[best],rmin=g.r.min(),rmax=g.r.max(),
                  expnum=[452575,452584,452593,453597,453606,453615],mjd=t,ra=ra,dec=dec,spread=spread)))
    v=pd.concat(out,ignore_index=True)
    print(v[v.expnum==453606].round(6).to_string(index=False))
    return v
def evaluate(p=storage,where=home,destcat=storage):
    d,origin,xy=ensemble()
    pred=pd.read_csv(p/'forecasts.csv')
    r=pred[pred.expnum==453606].copy()
    sky=r[['ra','dec']].to_numpy()
    a,m,b=[frame(d.loc[n],where,destcat) for n in seq]
    r['sn'],r['rproxy']=values(m,sky)
    cen=m.pixel(sky)
    r['x'],r['y']=cen.T
    for n,f in zip([453597,453615],[a,b]):
        diff,valid,param=subtract_pair(m.raw,f.raw)
        v=pred[pred.expnum==n][['ra','dec']].to_numpy()
        loc=m.pixel(v)
        r['d'+str(n)]=at(diff,*cen.T)
        r['neg'+str(n)]=-at(diff,*loc.T)
    # Flux on the S/N map at the old and future locations controls blends.
    for n,f in zip([453597,453615],[a,b]):
        v=pred[pred.expnum==n][['ra','dec']].to_numpy()
        r['sn'+str(n)]=values(f,v)[0]
        r['static'+str(n)]=values(m,v)[0]
    print(r.drop(columns=['ra','dec','expnum','mjd','rmin','rmax','spread']).round(3).to_string(index=False))
    return r
if __name__=='__main__':
    if '--predict' in sys.argv:forecast().to_csv(storage/'forecasts.csv',index=False)
    else:evaluate().to_csv(storage/'held.csv',index=False)
