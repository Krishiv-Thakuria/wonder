"""Measure curved TESS paths, their reversals and independent time segments."""
from tess_clean import *
from scipy.ndimage import map_coordinates
import pandas as pd


def estimate(h,v,xy):
    # Positions have shape (time, trial, 2). Reject trials near chip edges.
    t=np.broadcast_to(np.arange(len(h))[:,None],xy.shape[:2])
    pp=np.stack([t,xy[:,:,1],xy[:,:,0]])
    f=map_coordinates(h,pp,order=1,mode='constant',cval=0.)
    den=map_coordinates(v,pp,order=1,mode='constant',cval=0.)
    return f,den


def score(f,w):
    a=np.sum(f,axis=0)
    b=np.sum(w,axis=0)
    return a/np.sqrt(np.maximum(1.e-12,b))


def calibrated(raw,valid):
    x=raw[valid]
    c=np.median(x)
    sigma=1.4826*np.median(abs(x-c))
    return (raw-c)/sigma


def measure(t,h,v,track):
    # Common integer translations exclude a three-pixel region next to
    # the target. Keep comparable exposure support at each translation.
    y,x=np.mgrid[-h.shape[1]:h.shape[1],-h.shape[2]:h.shape[2]]
    o=np.c_[x.ravel(),y.ravel()]
    valid=(np.hypot(*o.T)>3.)
    for j,n in enumerate(h.shape[::-1][:2]):
        lo,hi=np.percentile(track[:,j],[5,95])
        valid&=(o[:,j]+lo>=2)&(o[:,j]+hi<n-2)
    shifts=np.vstack([[0.,0.],o[valid]])
    f,w=estimate(h,v,track[:,None,:]+shifts)
    good=(w.sum(axis=0)>.45*np.median(w.sum(axis=0)))
    good[0]=False
    if good.sum()<40:raise ValueError('too little translated sky')
    raw=score(f,w)
    result=calibrated(raw,good)
    used=np.flatnonzero(good)
    record=dict(total=result[0],fraction=w[:,0].sum()/np.median(w[:,good].sum(axis=0)),controls=len(used),
                exceed=int(sum(raw[good]>=raw[0])),flux=f[:,0].sum()/max(w[:,0].sum(),1.e-10))
    # Calibrate each segment against the same spatial translations.
    for j,ids in enumerate(np.array_split(np.arange(len(t)),5)):
        seg=calibrated(score(f[ids],w[ids]),good)
        record['seg'+str(j)]=seg[0]
        keep=np.ones(len(t),bool)
        keep[ids]=False
        record['omit'+str(j)]=calibrated(score(f[keep],w[keep]),good)[0]
    return record


def test(name):
    t,h,v,n,w,sha=product(name)
    from tess_site import trajectory
    track=w.all_world2pix(np.column_stack(lonlat(geocentric(name,t)-trajectory(name)(t))),0)
    print(name,len(t),'bins',n.sum(),'frames',t[0],t[-1],track[[0,len(t)//2,-1]].round(3),flush=True)
    records=[]
    u=(t-t[0])/(t[-1]-t[0])
    # Reverse traversal at the actual visit times, preserving time gaps.
    reverse=np.column_stack([np.interp(1-u,u,z) for z in track.T])
    for label,xy in [('direct',track),('reversed',reverse)]:
        r=measure(t,h,v,xy)
        print(label,{k:round(float(v),3) for k,v in r.items()},flush=True)
        records.append(dict(name=name,label=label,sha=sha,frames=n.sum(),**r))
    d=pd.DataFrame(records)
    d.to_csv(base/(name.replace(' ','')+'-scores.csv'),index=False)
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    test(p.parse_args().name)
