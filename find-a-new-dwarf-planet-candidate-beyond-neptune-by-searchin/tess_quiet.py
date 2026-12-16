"""Repeat the block experiment after downweighting temporally variable pixels."""
from tess_blocks import *
from tess_refine import refine
from scipy.ndimage import maximum_filter

def robust(h,v):
    # Estimate scatter separately for the discovery and held-out frames.
    z=h/np.sqrt(np.maximum(v,1.e-8))
    r=mad(z,0)
    typical=np.median(r[r>0])
    # A bright variable can have strong residuals within a few pixels.
    extra=maximum_filter(r,size=3)
    ratio=np.maximum(1.,extra/(typical*1.55))
    w=1./ratio**2
    w[ratio>4.]=0.
    q=np.clip(z,-4.4*typical,4.4*typical)
    print('scatter',round(float(typical),3),'masked',sum(w.ravel()==0),'downweighted',sum(w.ravel()<1.),flush=True)
    return q*np.sqrt(v)*w,v*w

def trim(t,h,v,n):
    # Keep all well-sampled bins. Isolated frames allow single outliers to dominate a shift.
    ok=n>=max(2,np.median(n)*.32)
    h,v=robust(h[ok],v[ok])
    return t[ok],h,v,n[ok]

def check(field,data=None):
    folder,chunks,w,sha=product_for(field) if data is None else data
    t,h,v,n=trim(*chunks[0])
    loc=trajectory('Sedna' if field<0 else '2022 TW58')
    a,paths=search(t,h,v,w,1.,loc)
    chosen=[]
    for r in a.itertuples():
        if paused():return
        track=r.direction*paths[r.index]+[r.x,r.y]
        try:m,best=refine(t,h,v,track)
        except ValueError:continue
        chosen.append((dict(direction=r.direction,rank=r.rank,index=r.index,x=r.x,y=r.y,dx=r.dx,dy=r.dy,
             trials=r.tested,templates=r.paths,initial=r.score,**m),best))
    # No source coordinates or selection cuts are adjusted after this point.
    pd.DataFrame([s for s,b in chosen]).to_csv(folder/'refined.csv',index=False)
    u,l,m,o=trim(*chunks[1])
    out=[]
    for z,best in chosen:
        track=CubicSpline(t,best,axis=0)(u)
        try:r=measure(u,l,m,track)
        except ValueError:continue
        pos=w.all_pix2world(track[[0,len(track)//2,-1]],0)
        sky=dict(zip(['ra0','dec0','ram','decm','ra1','dec1'],pos.ravel()))
        rec=dict(field=field,**z,validation=r['total'],controls=r['controls'],exceed=r['exceed'],relative=r['fraction'],
            weakest_held=min(r[f'seg{i}'] for i in range(5)),positive_held=sum(r[f'seg{i}']>0 for i in range(5)),
            flux=r['flux'],held_frames=o.sum(),discovery_frames=n.sum(),t0=u[0],tm=u[len(u)//2],t1=u[-1],**sky,sha=sha)
        if field<0 and z['direction']==1 and z['rank']==0:
            known=w.all_world2pix(np.column_stack(lonlat(geocentric('Sedna',u)-loc(u))),0)
            rec['offset']=np.sqrt(np.mean(norm(known-track)**2))
        out.append(rec)
    d=pd.DataFrame(out)
    d['coherent']=(d.positive>=4)&(d.positive_held>=4)&(d.out>3.)&(d.validation>3.)&(d.relative>.4)&(d.support>.4)
    d.to_csv(folder/'quiet.csv',index=False)
    print('rows',len(d),'coherent',sum(d.coherent))
    keys=['direction','rank','x','y','dx','dy','initial','out','weakest','validation','weakest_held','positive_held','coherent']
    print(d.sort_values('validation',ascending=False).groupby('direction').head(3)[keys].round(3).to_string(index=False))
    if field<0:print('known offset',d.offset.dropna().to_list())
    return d
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if paused():break
        check(int(arg))
