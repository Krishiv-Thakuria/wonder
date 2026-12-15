"""Search for two additional detections compatible with each measured velocity."""
from decam_short import *
def initial(x,d):
    a,c,w,o,h=projection(x,d)
    t=d.mjd.to_numpy()
    vel=np.array([x.vx,x.vy])
    ref=np.array([x.refx,x.refy])
    ii,jj=np.triu_indices(len(d),1)
    ok=(abs(t[jj]-t[ii])>.008)&(abs(d.V.values[ii]-d.V.values[jj])<1.18)
    i,j=ii[ok],jj[ok]
    diff=a[i]-a[j]
    f=c[i]-c[j]
    k=w[i]-w[j]
    # First minimize the rate difference along the parallax direction.
    fn=dot(f,f)+1.e-18
    z=-(dot(diff,f)/fn)
    z=np.clip(z,1/(x.rmax*1.12),1/max(28.,x.rmin*.88))
    r=diff+f*z[:,None]
    tol=1.05/abs(h[i])+1.05/abs(h[j])+.0008
    good=norm(r)<tol+norm(k)*np.sqrt(2*SYSTEM*z**3)
    i,j,f,k,diff,z,fn,lim=(a[good] for a in (i,j,f,k,diff,z,fn,tol))
    perp=k-f*(dot(k,f)/fn)[:,None]
    rad=-dot(diff,perp)/(dot(perp,perp)+1.e-20)
    esc=np.sqrt(2*SYSTEM*z**3)
    rad=np.clip(rad,-.92*esc,.92*esc)
    z=np.clip(-dot(diff+k*rad[:,None],f)/fn,1/(x.rmax*1.12),1/max(28.,x.rmin*.88))
    motion=a[i]+c[i]*z[:,None]+w[i]*rad[:,None]
    err=norm(motion-vel+(o[2]*vel+ref)*z[:,None])
    good=(err<.06+3*max(.16,x.rms)/x.lever+1/abs(h[i]))&(norm(diff+f*z[:,None]+k*rad[:,None])<lim*1.4)
    i,j,z,rad,motion=(a[good] for a in (i,j,z,rad,motion))
    if not len(i):return
    b=basis(vec(x.ra,x.dec))
    pos=np.c_[np.broadcast_to(o[:2],(len(i),2)),1/z]
    speed=np.c_[motion*24/AS,rad]/z[:,None]
    limit=np.sqrt(2*SYSTEM*z)
    speed*=np.minimum(1,.98*limit/norm(speed))[:,None]
    state=np.c_[(pos+speed*((1/z-o[2])/C)[:,None])@b,speed@b]
    return i,j,state
def solve(x,d,y):
    init=initial(x,d)
    if init is None:return []
    i,j,s=init
    v=vec(y.ra,y.dec)
    ty=y.mjd.to_numpy()
    times,ix=np.unique(d.mjd,return_inverse=True)
    o=observer(times,'W84')[ix]
    t=tdb(d.mjd.values)-tdb(x.mjd)
    u=vec(d.ra,d.dec)
    ot=observer(ty,'W84')
    rows=[]
    for start in range(0,len(s),512):
        sl=slice(start,start+512)
        a,b=i[sl],j[sl]
        dt=np.c_[np.tile(tdb(ty)-tdb(x.mjd),(len(a),1)),t[a],t[b]]
        xyz=np.concatenate([np.tile(v,(len(a),1,1)),u[a,None,:],u[b,None,:]],axis=1)
        obs=np.concatenate([np.tile(ot,(len(a),1,1)),o[a,None,:],o[b,None,:]],axis=1)
        state,rms=refine(s[sl].copy(),dt,obs,xyz)
        for n in np.flatnonzero((rms<.32)&negative(state)):
            st=state[n]
            sep=norm(predict(st[None],dt[n],obs[n])[0][0]-xyz[n])*AS
            if max(sep)>.61:continue
            m,p=d.iloc[a[n]],d.iloc[b[n]]
            e=elements(st)
            rows.append(dict(seed=x.id,first=m.id,second=p.id,mjd1=m.mjd,mjd2=p.mjd,
               nights=len({int(x.mjd),int(m.mjd),int(p.mjd)}),rms=rms[n],worst=max(sep),
               dv=np.ptp([x.V,m.V,p.V]),H=x.V-10*np.log10(e['r']),epoch=tdb(x.mjd),**e,**dict(zip(cols,st))))
    return rows
def search():
    speed=pd.read_csv(folder/'motion.csv')
    rows=[]
    for f in sorted(place.glob('[0-9]*.csv.gz')):
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        k=int(f.name.split('.')[0])
        x=speed.loc[k]
        y=group([k])
        d=pd.read_csv(f)
        if len(d)<2:continue
        a=solve(x,d,y)
        print(k,len(d),len(a),sum(u['nights']==3 for u in a),flush=True)
        rows.extend(a)
    if rows:
        h=pd.DataFrame(rows)
        h.to_csv(place/'links.csv',index=False)
        print('total',len(h),h.seed.nunique(),sum(h.nights==3),flush=True)
        print(h[h.nights==3].nsmallest(12,'rms').iloc[:,:13].round(3).to_string(index=False))
if __name__=='__main__':search()
