"""Check the first DECam night using image pixels outside the fitted 40 minutes."""
from decam_endpointgrid import *
def velocity(w,grid=None):
    x=pd.read_csv(w/'motion.csv').iloc[:11]
    v=pd.read_csv(w/'pixels.csv')
    t0,u,slope,err,vo=motion(x)
    b=basis(u)[:2]
    print('time',t0,'slope',slope,'sigma',err,flush=True)
    # Sample a dense grid on a common tangent plane. Keep original data
    # in the velocity prior alone and score only other images.
    ra,dec=lonlat(u)
    if grid is None:grid=np.mgrid[-5.5:.51:.025,-3.2:2.01:.025].reshape(2,-1).T
    a=pd.DataFrame(grid,columns=['vx','vy'])
    a['z']=norm(grid-slope)/err
    o=observer(np.array([t0]),'W84')[0]
    d=np.geomspace(24.,500.,250)
    rho=np.sqrt(d**2-o@o+(u@o)**2)-u@o
    ref=-AS*(vo@b.T)/rho[:,None]/24.
    esc=AS*np.sqrt(2*SYSTEM/d)/rho/24.
    a['bound']=np.concatenate([d[np.maximum(0,np.argmin(norm(g[:,None]-ref)-esc,axis=1))] for g in np.array_split(grid,32)])
    a['loss']=np.concatenate([np.min(norm(g[:,None]-ref)-esc,axis=1) for g in np.array_split(grid,32)])
    items=[]
    for r in v[(v.night==58724)&~v.used].itertuples():
        if not (w/'chips'/f'{r.expnum}.fits').exists():continue
        dt=(r.mid-t0)*24
        rd=np.column_stack(lonlat(unit(u+dt*grid@b/AS)))
        key=str(r.expnum)
        a[key]=sample(w/'chips',r,rd)
        items.append(key)
    a['raw']=a[items].clip(-5.,6.).sum(axis=1)
    a['mean']=a[items].mean(axis=1)
    a['total']=a.raw-.5*a.z**2
    a['edge']=a[items[0]]+a[items[-1]]
    for b in [a.nsmallest(1,'z'),a[a.z<4].nlargest(2,'total'),a[(a.z<4)&(a.loss<=0)].nlargest(2,'edge'),a[(a.z<4)&(a.loss<=0)].nlargest(1,'raw'),a.nlargest(1,'raw')]:
        print(b.round(3).to_string(index=False))
    return a
if __name__=='__main__':velocity(area/'4'/'106231_13010'/'broad')
