"""Fit a discovery arc plus a candidate old night, then independently predict further apparitions."""
from canfind_forecast import *
from pathlib import Path
import shutil
def residual(f,y):
    pos,cov,_=f.predict(y.mjd.to_numpy(),y.code.to_numpy())
    return AS*norm(vec(*pos.T)-vec(y.ra,y.dec)),np.sqrt(np.linalg.eigvalsh(cov)[:,1])
def join(w,ex,step=1.):
    old,g,x=compare(w)
    arc=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
    known=pd.concat([arc,x[x.extra]],ignore_index=True)
    y=timed(pd.read_csv(w/'forecast'/'measure.csv.gz'),ex).assign(code='W84')
    y=y[~y.measid.isin(x.measid)].drop_duplicates('measid').copy()
    assert not any(abs(arc.mjd.to_numpy()[:,None]-y.mjd.to_numpy()).ravel()<.00004)
    y['stage1'],y['unc1']=residual(g,y)
    near=abs(y.mjd-x.mjd.mean())<95
    short=y[near&(y.stage1<step)]
    d=pd.concat([known,short],ignore_index=True)
    f=Fit(d.mjd,d.code,d.ra,d.dec,d.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(g.state)
    y['stage2'],y['unc2']=residual(f,y)
    y['use']=np.where(near,y.stage1,y.stage2)<step
    fields=['expnum','mjd','V','stage1','unc1','stage2','unc2','use']
    print(y[fields].round(4).to_string(index=False),flush=True)
    added=y[y.use].copy()
    assert added.expnum.is_unique
    z=pd.concat([known,added],ignore_index=True)
    final=Fit(z.mjd,z.code,z.ra,z.dec,z.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(f.state)
    z['err']=norm(final.res)
    print('additional near and far',len(short),len(added)-len(short),'new total',len(z)-len(arc),'published',len(arc),'fit',len(z),'RMS',final.rms,'maximum',z.err.max())
    print('elements', {k:round(v.item(),6) for k,v in elements(final.state).items()})
    z["year"]=pd.to_datetime(z.mjd,unit="D",origin="1858-11-17").dt.year
    for yr,s in z[z.code=='W84'].groupby('year'):
        train=z[z.year!=yr]
        hold=Fit(train.mjd,train.code,train.ra,train.dec,train.sig,epoch=final.epoch,limits=(55000.,62000.)).solve(final.state)
        err,sigma=residual(hold,s)
        print('omit',yr,len(s),'max',round(max(err),4),'major',round(max(sigma),4),flush=True)
    return final,z,y
if __name__=='__main__':
    ex=all_visits()
    for k in ids:
        w=folder/'identify'/str(k)
        if (w/'forecast'/'measure.csv.gz').exists():join(w,ex)
