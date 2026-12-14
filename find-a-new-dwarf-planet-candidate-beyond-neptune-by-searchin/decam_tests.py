"""Equal-weight signed photometry at the frozen predictions and local offsets."""
import numpy as np,pandas as pd
from sky import AS,DATA,vec,norm
from decam_measure import measure
from decam import subset
from scipy.ndimage import map_coordinates
from pixels import mad,project

def trial(fr,offset):
    # Compute the filter at the exact subpixel centre of each trial.
    pt=fr.pix(offset)
    pos=np.rint(pt).astype(int)
    u,v=pos.T
    inside=(u>=11)&(v>=11)&(u+11<fr.im.shape[1])&(v+11<fr.im.shape[0])
    out=np.full(len(u),np.nan)
    xx,yy=np.mgrid[-10:11,-10:11][::-1].reshape(2,-1)
    samples=fr.im[v[inside,None]+yy,u[inside,None]+xx]
    du,dv=(pos[inside]-pt[inside]).T
    model=map_coordinates(fr.pspline,[yy+dv[:,None]+fr.n,xx+du[:,None]+fr.n],prefilter=False)
    k=model-(model@fr.basis)@fr.basis.T
    val=np.sum(samples*k,axis=1)/np.sum(k*k,axis=1)
    val[(samples==0).any(axis=1)|~np.isfinite(samples).all(axis=1)]=np.nan
    out[inside]=val
    return out

def run():
    d=pd.read_csv(DATA/'measurements.csv').sort_values('mjd')
    s=subset().set_index('id',drop=False)
    off=np.mgrid[-13:14,-13:14].reshape(2,-1).T*2.5
    off=np.vstack([[0.,0.],off[norm(off)>=5.]])
    z=[]
    for row in d.itertuples():
        r=next(s.loc[[row.id]].itertuples())
        fr=measure(r,return_frame=True)
        value=trial(fr,off)
        if not np.isfinite(value[0]):raise ValueError('masked target '+row.id)
        if abs(value[0]-row.flux)>.1:raise ValueError('filter mismatch '+row.id)
        local=value[1:][np.isfinite(value[1:])]
        q=(value-np.median(local))/mad(local)
        print(r.id,'local',round(q[0],3),'higher',sum(q[1:]>=q[0]),'/',len(local),flush=True)
        z.append(q)
    z=np.clip(np.array(z),-4.,4.)
    nights=np.floor(d.mjd.values-.5).astype(int)
    def stack(keep):
        a=z[keep]
        a=a[:,np.isfinite(a).all(axis=0)]
        y=a.sum(axis=0)
        val=(y[0]-np.median(y[1:]))/mad(y[1:])
        return round(float(val),3),int(sum(y[1:]>=y[0])),len(y)-1
    print('all',len(d),'over',len(np.unique(nights)),stack(nights>0))
    for n in np.unique(nights):
        print('omit',n,stack(nights!=n))
    print('omit May and June 8',stack(~np.isin(nights,[58616,58641])))
    refs=[DATA/(name+'.bg.csv') for name in d.id]
    if all(path.exists() for path in refs):
        values=[]
        for path in refs:
            df=pd.read_csv(path)
            b=df[df.survey=='PS1']
            values.append(abs(b.fixed).max() if len(b)==3 else np.inf)
        clean=np.array(values)<2.5
        print('quiet g r i references',clean.sum(),stack(clean))
        print('quiet except May and June 8',stack(clean&~np.isin(nights,[58616,58641])))
    rng=np.random.default_rng(4473)
    sims=np.zeros(100000)
    for n in np.unique(nights):
        a=z[nights==n,1:]
        a=a[:,np.isfinite(a).all(axis=0)]
        sims+=rng.choice(a.sum(axis=0),len(sims))
    print('shift independently by night, controls >= target',sum(sims>=z[:,0].sum()),'/',len(sims))
    pair=d[d.id.str.contains('_190608_')].sort_values('mjd')
    if len(pair)==2:
        obs=pair[['ra','dec']].values
        pred=pair[['pred_ra','pred_dec']].values
        diff=project(obs[1:],obs[0])[0]
        model=project(pred[1:],pred[0])[0]
        sigma=np.sqrt(np.sum(pair[['err_e','err_n']].values**2,axis=0))
        print('June 8 east,north expected, measured, random errors',model,diff,sigma)
        for name,shift in [('stationary',np.zeros(2)),('orbit',model)]:
            print(name,'chi2',np.sum(((diff-shift)/sigma)**2))
if __name__=='__main__':run()
