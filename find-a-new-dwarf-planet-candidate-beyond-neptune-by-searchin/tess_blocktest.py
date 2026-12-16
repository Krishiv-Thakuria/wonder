"""Blind recovery of simulated orbits in real sector 7 background pixels."""
from tess_quiet import *
from sky import EQ2ECL
from orbit import Gravity

def bodies(t,w):
    loc=trajectory('2022 TW58')
    mid=np.mean(t[[0,-1]])
    observer=lambda u:earth(u)+loc(u)
    o=observer(np.array([mid]))[0]
    g=Gravity(t.min()-10,t.max()+10)
    result=[]
    for j,r in enumerate([53.,79.,130.,210.,61.,95.,145.,240.]):
        x=44+np.sin(j*7.21)*3
        y=10.+9.*j
        u=vec(*w.all_pix2world([[x,y]],0)[0])
        position=u*r+o
        tangent=unit(np.cross(EQ2ECL[2],position))
        normal=unit(np.cross(position,tangent))
        theta=.18*np.sin(j)
        velocity=(np.cos(theta)*tangent+np.sin(theta)*normal)*np.sqrt(SYSTEM/norm(position))
        at= g.integrate(np.r_[position,velocity],mid-r/C,t.min()-5,t.max()+1)
        def project(tt,at=at):
            te=tt
            obs=observer(tt)
            for _ in range(4):
                d=at(te)[:,:3]-obs
                te=tt-norm(d)/C
            return w.all_world2pix(np.column_stack(lonlat(d)),0)
        result.append((r,project))
    return result

def inject(field,levels=(.18,.30,.48,.72)):
    t,im,w,sha=read(field)
    sy,sx=im.shape[1:]
    yy,xx=np.indices((sy,sx))
    tracks=bodies(t,w)
    truth=np.stack([fn(t) for r,fn in tracks])
    print('range',np.round([truth.min(axis=1),truth.max(axis=1)],2),flush=True)
    dist=norm(truth[None]-truth[:,None])
    print('min separation',dist[np.triu_indices(len(tracks),1)].min(),flush=True)
    pattern=np.zeros_like(im)
    for tr in truth:
        sig=.76
        px=np.exp(-.5*((xx[0]-tr[:,0,None])/sig)**2)
        py=np.exp(-.5*((yy[:,0]-tr[:,1,None])/sig)**2)
        pattern+=py[:,:,None]*px[:,None,:]/(2*np.pi*sig**2)
    mask=np.floor((t-t.min())/.83).astype(int)%3==1
    folder=place/str(field)
    rows=[]
    for flux in (0.,*levels):
        if paused():return
        p=folder/('injected-%.3f'%flux)
        if flux==0:
            d=pd.read_csv(folder/'quiet.csv')
        elif (p/'quiet.csv').exists():
            d=pd.read_csv(p/'quiet.csv')
        else:
            p.mkdir(exist_ok=True)
            chunks=[reduce(t[a],im[a]+flux*pattern[a]) for a in (~mask,mask)]
            d=check(field,(p,chunks,w,sha))
        a=d[d.direction==1]
        times=a[['t0','tm','t1']].iloc[0].to_numpy()
        coordinates=a[['ra0','dec0','ram','decm','ra1','dec1']].to_numpy().reshape(-1,2)
        matched=w.all_world2pix(coordinates,0).reshape(-1,3,2)
        for j,(r,fn) in enumerate(tracks):
            truth3=fn(times)
            sep=np.sqrt(np.mean(norm(matched-truth3)**2,axis=1))
            best=a.iloc[np.argmin(sep)]
            entry=dict(field=field,flux=flux,body=j,range_au=r,nearest=sep.min(),selected=sep.min()<1.,
                       passed=sep.min()<1. and bool(best.coherent),rank=best['rank'],score=best.initial,
                       out=best.out,validation=best.validation,positive=best.positive_held,sha=sha)
            rows.append(entry)
        a=pd.DataFrame(rows)
        a.to_csv(folder/'simulated.csv',index=False)
        print(a.groupby('flux')[['selected','passed']].sum(),flush=True)
    return a
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if paused():break
        inject(int(arg))
