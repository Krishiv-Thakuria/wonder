"""Verify the 2025 ND189 identification and the proposed 2017 extension from compact inputs."""
from pathlib import Path
import sys,shutil
import numpy as np,pandas as pd
from sky import vec,AS,norm,basis,elements,unit
from orbit import Fit
folder=Path('measurements/ND189')
cols=['x','y','z','vx','vy','vz']

def freeze():
    from survey_api import ROOT
    p=ROOT/'decadrift'/'nd189'
    folder.mkdir(exist_ok=True,parents=True)
    for name in ('known.csv','six.csv','visits.csv','state.csv','ls.csv'):
        shutil.copyfile(p/name,folder/name)
    shutil.copyfile(p/'36ce52a3dafb4cc7.csv.gz',folder/'nsc.csv.gz')

def fit(a,s):
    return Fit(a.mjd,a.code.to_numpy(),a.ra,a.dec,a.sig,epoch=s.epoch,
               limits=(55000.,62500.)).solve(s[cols].to_numpy(float))
def check(f,a):
    u,c,_=f.predict(a.mjd,a.code.to_numpy())
    return AS*norm(vec(a.ra,a.dec)-vec(*u.T)),np.sqrt(np.linalg.eigvalsh(c)[:,1])

def replay(root=folder):
    a=pd.read_csv(root/'known.csv')
    b=pd.read_csv(root/'six.csv',dtype={'measurement_id':'string'})
    s=pd.read_csv(root/'state.csv').iloc[0]
    assert len(b)==6 and b.measurement_id.is_unique and b.mjd.min()>a.mjd.max()+200
    pair=pd.concat([a,b],ignore_index=True)
    d=fit(pair,s)
    m=fit(a,s)
    err,formal=check(m,b)
    print('2025 alone, 2026 error range',err.min(),err.max(),'formal major',formal.max())
    for k,u in b.groupby('group'):
        f=fit(pd.concat([a,b[b.group!=k]],ignore_index=True),s)
        diff,unc=check(f,u)
        print('omit alert group',k,'n',len(u),'worst',max(diff),'formal major',max(unc))
    # Recompute the predicted sky motion at every DECam exposure midpoint.
    t=pd.read_csv(root/'visits.csv')
    x=pd.read_csv(root/'nsc.csv.gz')
    mid=t.mjd+t.exptime/172800.
    np.testing.assert_allclose(mid,t.mid,atol=2.e-9,rtol=0.)
    rd,c,_=d.predict(mid,'W84')
    np.testing.assert_allclose(rd,t[['lon','lat']],atol=1.e-7,rtol=0.)
    t=t.assign(position=np.arange(len(mid)))
    q=x.merge(t[['exposure','position','expnum','mid','fwhm']],on='exposure',suffixes=('','_visit'),validate='many_to_one')
    assert q.measid.is_unique
    np.testing.assert_allclose(q.mjd,q.mid-t.set_index('expnum').exptime.loc[q.expnum].to_numpy()/172800.,atol=.00002,rtol=0.)
    q=q.assign(mjd=q.mid,code='W84',sig=np.hypot(np.maximum(q.raerr,q.decerr),.085))
    k=q.position.to_numpy()
    u=vec(*rd.T)[k]
    offset=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],vec(q.ra,q.dec)-u)
    w=np.linalg.inv(c[k]+np.eye(2)*.23**2)
    q['scaled']=np.sqrt(np.einsum('ni,nij,nj->n',offset,w,offset))
    q['sep']=norm(offset)
    q['V']=q.mag_auto+q['filter'].map({'g':-.43,'r':.30,'i':.54})
    sel=q[(q['flags']==0)&(abs(q.V-b.V.median())<1.15)&(q.scaled<4.)].copy()
    # Count exposures agreeing at each trial offset from the nominal track.
    inds=sel.index.to_numpy()
    gap=norm(offset[inds,None,:]-offset[None,inds,:])
    sel['support']=[sel[ok].expnum.nunique() for ok in gap<.32]
    best=sel.sort_values(['support','scaled'],ascending=[False,True]).index[0]
    near=norm(offset[inds]-offset[best])<.32
    y=sel[near].sort_values('mjd')
    print('measurements',len(x),'in visits',len(q),'selected for clustering',len(sel),'agreed',len(y))
    print(y[['measid','objectid','sep','scaled','filter','mag_auto','fwhm']].round(4).to_string(index=False))
    assert y.expnum.is_unique and len(y)==6
    assert set(y.objectid)=={'135849_38268','135849_20011','135849_38509'}
    # Test against a constant location and an unknown constant offset from
    # the predicted trajectory. Both models adjust exactly two parameters.
    direction=vec(y.ra,y.dec)
    sky=unit(direction.mean(axis=0))
    pos=AS*(direction-sky)@basis(sky)[:2].T
    def loss(x):
        return np.sum((norm(x-np.average(x,axis=0,weights=1/y.sig.to_numpy()**2))/y.sig.to_numpy())**2)
    print('stationary chi2',loss(pos),'moving chi2',loss(offset[y.index]),'span arcsec',norm(pos[-1]-pos[0]))
    models=pd.read_csv(root/'ls.csv')
    nearest=AS*norm(direction[:,None]-vec(models.ra,models.dec)).min() if len(models) else np.inf
    print('closest DR10 model in saved sample',nearest)
    one=fit(pd.concat([pair,y.iloc[:1]],ignore_index=True),s)
    print('other five after one 2017 anchor',check(one,y.iloc[1:])[0])
    for label,held,train in [('2017',y,pair),('2025',a,pd.concat([b,y])),('2026',b,pd.concat([a,y]))]:
        h=fit(train,s)
        err,formal=check(h,held)
        print('omit',label,'worst',max(err),'formal major',max(formal))
    all_data=pd.concat([y,a,b],ignore_index=True).sort_values('mjd')
    assert set(all_data.measurement_id.dropna())==set(b.measurement_id)
    final=fit(all_data,s)
    print('joint',len(all_data),'days',np.ptp(all_data.mjd.to_numpy()),'RMS',final.rms,'max',max(norm(final.res)))
    print('orbit',{k:round(float(v),6) for k,v in elements(final.state).items()})
    assert final.rms<.18 and elements(final.state)['e']<1
    all_data['residual']=norm(final.res)
    return final,all_data

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    f,a=replay()
    if '--freeze' in sys.argv:
        a[['code','mjd','ra','dec','sig','measurement_id','measid','residual']].to_csv(folder/'joint.csv',index=False)
        pd.DataFrame([dict(epoch=f.epoch,**dict(zip(cols,f.state)))]).to_csv(folder/'solution.csv',index=False)
