"""Forced measurements on PS1 warps along three paths derived without PS1 pixels."""
from decam_g5six import *
from ps1_measure import filtered
from orbit import Fit
from ps1 import retrieve
import hashlib,sys,time
from sky import tdb,observer,basis,lonlat
q=folder/'mixed'/'ps1'
packet=root/'ps1'
def download(where=q):
    where.mkdir(parents=True,exist_ok=True)
    x=pd.read_csv(packet/'ps1.csv')
    for r in x[x.badflag==0].itertuples():
        fresh=not (where/r.shortname).exists()
        retrieve(r,208,where)
        if fresh:time.sleep(31)
def measure(where=q,save=False):
    if save:packet.mkdir(exist_ok=True)
    x,r=data()
    f=solve(x,r)
    y=pd.read_csv(root/'conditional.csv')
    g=solve(y,r)
    z=pd.read_csv(root/'combined.csv')
    combined=Fit(z.mjd,z.site,z.ra,z.dec,z.sig,epoch=g.epoch,limits=(49000.,63000.)).solve(g.state)
    ps1=pd.read_csv((where if save else packet)/'ps1.csv')
    if save:ps1.to_csv(packet/'ps1.csv',index=False)
    audit=[]
    paths=[]
    for row in ps1[ps1.badflag==0].itertuples():
        path=where/row.shortname
        assert path.parent==where and path.suffix=='.fits'
        audit.append(dict(filename=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        h=fits.getheader(path)
        t=Time(h['MJD-OBS'],format='mjd',scale=h['TIMESYS'].lower()).utc.mjd+h['EXPTIME']/172800.
        assert abs(t-row.mjd)<.002
        paths.append((row,t,h))
    t=np.array([b for a,b,c in paths])
    assert len(np.unique(t))==len(t)
    pos,_,_=f.predict(t,'F51')
    refined,_,_=g.predict(t,'F51')
    joint,_,_=combined.predict(t,'F51')
    # The trajectory of the main uncertainty axis is coherent across all image times.
    ut=np.r_[55400.,t]
    v,du,_=f.evaluate(f.state,tdb(ut),observer(ut,'F51'))
    j=AS*np.einsum('nij,njk->nik',basis(v)[:,:2],du)
    val,axis=np.linalg.eigh(j[0]@f.cov@j[0].T)
    direction=f.cov@j[0].T@axis[:,-1]/np.sqrt(val[-1])
    slopes=j[1:]@direction
    off=np.mgrid[-8:9,-8:9].reshape(2,-1).T*1.85
    off=np.vstack([[0.,0.],off[norm(off)>4.2]])
    grid=np.arange(-2.5,2.51,.125)
    rows=[];samples=[]
    for k,(row,tm,h) in enumerate(paths):
        sigma=np.clip(h.get('CHIP.SEEING',5.)/2.355,1.25,4.)
        field=filtered(fits.getdata(where/row.shortname),sigma)
        if field is None:continue
        img,ok,noise=field
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',FITSFixedWarning)
            w=WCS(h,naxis=2)
        predicted=project(refined[k:k+1],pos[k])
        shifts=np.vstack([np.zeros(2),predicted,project(joint[k:k+1],pos[k]),grid[:,None]*slopes[k]])
        coords=unproject((off[:,None]+shifts).reshape(-1,2),pos[k])
        x0,y0=w.all_world2pix(coords,0,quiet=True).T
        z=at(img,x0,y0)
        z[at(ok.astype(float),x0,y0)<.999]=np.nan
        z=z.reshape(len(off),len(shifts))
        mag={'g':23.65,'r':22.92,'i':22.50,'z':22.40,'y':22.45}[row.filter]
        weight=h['EXPTIME']*10**(.4*(h['FPA.ZP']-mag))/noise
        if not .01<weight<15:continue
        rows.append(dict(mjd=tm,night=int(tm),band=row.filter,weight=weight,sigma=sigma,noise=noise,
                         east=predicted[0,0],north=predicted[0,1],dx=slopes[k,0],dy=slopes[k,1],
                         original=z[0,0],updated=z[0,1],joint=z[0,2],filename=row.shortname))
        samples.append(z)
    a=pd.DataFrame(rows)
    z=np.clip(np.stack(samples),-4,4)
    if save:
        pd.DataFrame(audit).to_csv(packet/'digests.csv',index=False)
        a.to_csv(packet/'tests.csv',index=False)
        np.savez_compressed(packet/'samples.npz',grid=grid,off=off,values=z.astype('float32'))
    else:
        assert a.filename.tolist()==pd.read_csv(packet/'tests.csv').filename.tolist()
        assert np.allclose(z,np.load(packet/'samples.npz')['values'],atol=.0002,equal_nan=True)
    return report_all(a,z,grid)
def report_all(a,z,grid):
    wt=a.weight.to_numpy()
    def score(w):
        nums=np.nansum(z*w[:,None,None],axis=0)
        den=np.sqrt(np.sum((np.isfinite(z)*w[:,None,None])**2,axis=0))
        stack=nums/np.maximum(den,.000001)
        return (stack-np.median(stack[1:],axis=0))/mad(stack[1:],axis=0)
    scores=score(wt)
    def report(label,x):
        print(label,'robust contrast',round(x[0],3),'equal or higher',sum(x[1:]>=x[0]),'of',len(x)-1)
    print('images',len(pd.read_csv(packet/'digests.csv')),'filtered',len(a),'center usable',a.updated.notna().sum(),'nights',a[a.updated.notna()].night.nunique())
    report('17 points',scores[:,0])
    report('26 points',scores[:,1])
    report('47 points',scores[:,2])
    report('max on grid',scores[:,3:].max(axis=1))
    print('max at',grid[scores[0,3:].argmax()])
    year=np.array([j.year for j in Time(a.mjd.to_numpy(),format='mjd').datetime])
    for v in np.unique(year):
        d=score(wt*(year==v))
        print(v,sum((year==v)&a.updated.notna()),d[0,:3].round(3))
        other=score(wt*(year!=v))
        report(f'26 without {v}',other[:,1])
        report(f'47 without {v}',other[:,2])
    return scores
def replay():
    with np.load(packet/'samples.npz',allow_pickle=False) as d:
        return report_all(pd.read_csv(packet/'tests.csv'),d['values'].astype(float),d['grid'])
if __name__=='__main__':
    if '--download' in sys.argv:download()
    if '--images' in sys.argv:measure()
    else:replay()
