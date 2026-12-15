"""Measure three PS1 centroids and test the 2014 prediction."""
from decam_panprior import *
from scipy.ndimage import map_coordinates
from sky import unit
test_id='141952_117771'
training=[56474,56479,56486,56488]
def model(path=saved):
    v=pd.read_csv(path/'stripfits.csv')
    a=v[v.id==test_id].iloc[0]
    return a[cols].to_numpy(float),a.epoch
def detect(d,x,seed,e,precision=.025):
    # Accumulate a small profile at common tangent offsets. No lifting
    # masked pixels from another frame or matching through a detector gap.
    records=[]
    g=np.arange(-1.1,1.11,precision)
    offsets=np.stack(np.meshgrid(g,g),axis=-1).reshape(-1,2)
    for day in sorted(set(int(a.t) for a in x)):
        data=[]
        for f in [f for f in x if int(f.t)==day]:
            v=predict(seed[None,:],np.array([tdb(f.t)-e]),observer(np.array([f.t]),'F51'))[0][0,0]
            rd=lonlat(v)
            pts=f.w.all_world2pix(unproject(offsets,rd),0)
            ok=map_coordinates(f.valid.astype(float),pts.T[::-1],order=1)>.995
            if ok.mean()<.96:continue
            h=map_coordinates(f.score,pts.T[::-1],order=3)
            data.append((f.t,f.r.band,h,f.expected,v))
        if not data:continue
        t,b,m,w,u=map(np.asarray,zip(*data))
        w=np.clip(w,1.,4.)
        z=m.T@w/np.linalg.norm(w)
        j=np.argmax(z)
        pos=offsets[j]
        mid=np.average(t,weights=w*w)
        v=predict(seed[None,:],np.array([tdb(mid)-e]),observer(np.array([mid]),'F51'))[0][0,0]
        sky=unproject(pos[None,:],lonlat(v))[0]
        print('night',day,len(t),''.join(b),'center score',round(z[norm(offsets).argmin()],3),'peak',round(z[j],3),
              np.round(pos,3),'values',np.round(m[:,j],3),flush=True)
        records.append(dict(day=day,n=len(t),bands=''.join(b),peak=z[j],dx=pos[0],dy=pos[1],mjd=mid,ra=sky[0],dec=sky[1],code='F51'))
    return pd.DataFrame(records)
def fit(d,q,s,e,extra=False):
    a=d[['ra','dec','mjd']].copy()
    a['code']='W84'
    extra_row=pd.read_csv(saved/'strip.csv').set_index('id').loc[test_id]
    z=pd.concat([a,q[['ra','dec','mjd','code']]],ignore_index=True)
    if extra:z.loc[len(z)]=[extra_row.ra,extra_row.dec,extra_row.mid,'W84']
    n=z.groupby(z.mjd.astype(int)).mjd.transform('size').to_numpy()
    sig=np.where(z.code=='W84',np.sqrt(.10**2+.035**2*n),.16)
    f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,sig,epoch=e,limits=(54800.,61650.)).solve(s)
    u=elements(f.state)
    print('extra',extra,'fit',f.rms,'r H a q e inc',np.round([u['r'],22.8-5*np.log10(u['r']*(u['r']-1)),u['a'],u['q'],u['e'],u['inc']],4))
    print('PS1 residuals',f.res[len(d):].round(4))
    t=np.array([56417.333,56501.300,56516.282,extra_row.mid,57865.,58605.])
    y,cov,r=f.predict(t,np.array(['W84','F51','F51','W84','W84','W84']))
    print('predictions',np.c_[t,y,np.sqrt(np.linalg.eigvalsh(cov))].round(6))
    print('2014 error',AS*norm(vec(*y[3])-vec(extra_row.ra,extra_row.dec)),flush=True)
    return f
def run(path=where):
    d=verify()
    x=[a for a in images(path,training,False) if .5<a.ksum<1.5]
    s,e=model()
    q=detect(d,x,s,e)
    use=q[q.day.isin([56474,56486,56488])]
    g=fit(d,use,s,e)
    f=fit(d,use,s,e,True)
    return q,g,f
if __name__=='__main__':run()
