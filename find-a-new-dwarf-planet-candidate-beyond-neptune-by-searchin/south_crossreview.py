"""Propagate the mixed hemispheres through independent weak detections."""
from south_crosssearch import *
from sky_jointtest import vectors,predict
from ztf_extra import offsets
from orbit import Gravity
from scipy.stats import chi2

def evaluate(a,v,d,t,o,u,g):
    f=Fit(v.mjd,v.code.to_numpy(),v.ra,v.dec,v.sigma,epoch=a.epoch)
    f.g=g
    f.solve(a[statecols].to_numpy(float))
    e=elements(f.state)
    r=dict(**e,**dict(zip(statecols,f.state)),epoch=f.epoch,chi=f.chi2,rms=f.rms,maxerr=max(norm(f.res)),
           H=v.V.median()-5*np.log10(e['r']*norm(f.state[:3]-f.obs).mean()),
           spread=a.spread,south=a.southern,ids=' '.join(v.id),p=chi2.sf(f.chi2,2))
    if e['e']>=1 or e['q']<8. or f.rms>.36 or r['maxerr']>.69 or r['H']>6.4:return r,[]
    # The raw sample used for the test retains low-stellarity objects
    # and poorer-quality points excluded from proposing tracks.
    timegap=np.min(abs(d.mjd.to_numpy()[:,None]-v.mjd.to_numpy()),axis=1)
    ok=(timegap>.43)&(abs(d.V.to_numpy()-v.V.median())<1.38)
    r['tests']=int(ok.sum())
    if not ok.any():return r,[]
    tt,ii=np.unique(t[ok],return_inverse=True)
    # Separate the observatories even on an exactly equal timestamp.
    if d.loc[ok].drop_duplicates(['code','mjd']).shape[0]==len(tt):
        jj=np.unique(t[ok],return_index=True)[1]
        pu=predict(f,tt,o[ok][jj])[ii]
    else:pu=predict(f,t[ok],o[ok])
    err=norm(pu-u[ok])*AS
    r['near']=err.min()
    ix=np.flatnonzero(err<20.)
    if len(ix)==0:return r,[]
    dd=AS*np.einsum('nij,nj->ni',basis(pu[ix])[:,:2],u[ok][ix]-pu[ix])
    gap=norm(dd[:,None]-offsets)
    h=d.iloc[np.flatnonzero(ok)[ix]].copy()
    h['sep']=gap.min(axis=1)
    h['control']=gap.argmin(axis=1)
    return r,h[h.sep<2.25].to_dict('records')

def field(w,r,x,tree,g):
    q=pd.read_csv(w/'states.csv.gz')
    s=pd.read_csv(w/'seeds.csv.gz').set_index('idx')
    d=assemble(r,x,tree,clean=False)
    t,o,u=vectors(d)
    rows=[];hits=[]
    for j,a in q.sort_values(['rms','spread']).iterrows():
        if stop() or (area/'stop').exists():return
        v=s.loc[a[keys].to_numpy(int)]
        try:
            b,h=evaluate(a,v,d,t,o,u,g)
            rows.append(dict(row=j,**b))
            hits.extend(dict(row=j,**hit) for hit in h)
        except (ValueError,np.linalg.LinAlgError,ArithmeticError):continue
        if len(rows)%300==0:
            pd.DataFrame(rows).to_csv(w/'partial.csv.gz',index=False)
            print('intermediate',w.parent.name,r.field,len(rows),len(hits),flush=True)
    if not rows:return
    a=pd.DataFrame(rows)
    if hits:pd.DataFrame(hits).to_csv(w/'hits.csv',index=False)
    a.to_csv(w/'gravity.csv.gz',index=False)
    print('done',w.parent.name,r.field,len(q),len(a),int(a.tests.sum()) if 'tests' in a else 0,'near',len(hits),'central',sum(j['control']==0 for j in hits),flush=True)

def live(minutes=124,labels=('edges-clean','middle-clean')):
    x=south()
    tree=cKDTree(vec(x.ra,x.dec))
    g=Gravity(55000.,62000.)
    table=pd.read_csv(area/'fields.csv')
    end=time.monotonic()+minutes*60
    while time.monotonic()<end:
        done=0
        for r in table.sort_values('clean').itertuples():
            for label in labels:
                if stop() or (area/'stop').exists() or time.monotonic()>end:return
                w=area/label/str(r.field)
                if (w/'stats.json').exists() and (w/'states.csv.gz').exists() and not (w/'gravity.csv.gz').exists():
                    field(w,r,x,tree,g)
                    done+=1
        if not done:time.sleep(72)

if __name__=='__main__':live()
