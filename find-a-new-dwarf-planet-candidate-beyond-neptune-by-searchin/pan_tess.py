"""Check two PS1 trajectories in TESS sectors 18 and 44, years after their last detections."""
from pan_space import *
from tess_clean import clean,bins,smooth,frame
from tess_access import cut,io,fits,hashlib,base
from tess_site import trajectory
from tess_stack import measure
from tess_one import one
from tess_blind import search
from astropy.time import Time
from sky import unit,lonlat
from pathlib import Path
import argparse,time

saved=Path('measurements')


def detection(k,live):
    tag='pan-89-'+str(k)+'-'
    w=out/'089' if live else saved
    d=pd.read_csv(w/(tag+'timestamps.csv'))
    r=pd.read_csv(w/(tag+'state.csv')).iloc[0]
    a=d[d.used]
    g=Fit(a.mjd.values,site,a.ra.values,a.dec.values,.25,epoch=r.epoch,limits=(54500.,61600.)).solve(r[states].values.astype(float))
    if live:
        d.to_csv(saved/(tag+'timestamps.csv'),index=False)
        pd.DataFrame([r]).to_csv(saved/(tag+'state.csv'),index=False)
    print('refit',k,len(a),'rms',g.rms,'V',a.V.median(),np.ptp(a.V),flush=True)
    return g


sector={0:44,6:18}


def sky(g,t,k):
    tt=Time(t,format='mjd',scale='tdb').utc.mjd
    rd,c,rho=g.predict(tt,'500')
    v=vec(*rd.T)*rho[:,None]-trajectory('sector'+str(sector[k]))(t)
    return np.column_stack(lonlat(v)),np.sqrt(np.linalg.eigvalsh(c)[:,1])


def pointing(g,k,check):
    t=np.array([-13.,0.,13.])+(59511. if k==0 else 58803.)
    p,s=sky(g,t,k)
    a,b=map(float,np.round(p[1],5))
    print('predictions',k,p.round(6),s.round(3),flush=True)
    if check:
        data=cut(a,b,sector[k],3,3)
        with fits.open(io.BytesIO(data)) as f:
            h=f[1].header
            w=frame(h)
            tr=w.all_world2pix(p,0)
            print('physical',tr+[h['1CRV5P'],h['2CRV5P']],'delta',np.ptp(tr,axis=0),flush=True)
    return a,b


def survey(g,k,inject,scan):
    a,b=pointing(g,k,False)
    data=cut(a,b,sector[k],*((30,68) if k==0 else (76,38)))
    tag=f'ps1-{k}'
    with fits.open(io.BytesIO(data)) as f:
        h=f[1].header
        w=frame(h)
        d=f[1].data
        mjd=d['TIME']+h['BJDREFI']+h['BJDREFF']-2400000.5-np.nan_to_num(d['TIMECORR'])
        good=(d['QUALITY']==0)&np.isfinite(mjd)
        t=mjd[good]
        im=np.array(d['FLUX'][good],dtype='f4')
        print('coverage',len(mjd),len(t),hashlib.sha256(data).hexdigest(),flush=True)
    tt,res,wt,ref=clean(t,im)
    u,h,v,n=bins(tt,*smooth(res,wt))
    path,s=sky(g,u,k)
    xy=w.all_world2pix(path,0)
    print('pixel range',xy.min(axis=0),xy.max(axis=0),flush=True)
    records=[]
    for dx,dy in [(0.,0.),(.5,0.),(-.5,0.),(0.,.5),(0.,-.5)]:
        z=measure(u,h,v,xy+[dx,dy])
        print('test',k,dx,dy,round(z['total'],3),z['exceed'],z['controls'],round(z['flux'],3),flush=True)
        records.append(dict(k=k,x=dx,y=dy,n=int(n.sum()),sig=s.max(),sha=hashlib.sha256(data).hexdigest(),**z))
    pd.DataFrame(records).to_csv(base/(tag+'-test.csv'),index=False)
    if scan:
        a,_=search(u,h,v,w,1.,trajectory('sector'+str(sector[k])))
        a.to_csv(base/(tag+'-scan.csv'),index=False)
    if inject:
        xy=w.all_world2pix(sky(g,t,k)[0],0)
        one(tag,t,im,w,xy,[(0,0),(2,3),(-2,-3),(4,-6),(-4,6),(5,9),(-5,-9),(0,-12),(0,12)],[0.,.3,.6,1.],tag)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',type=int,nargs='+')
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--pixels',action='store_true')
    p.add_argument('--inject',action='store_true')
    p.add_argument('--scan',action='store_true')
    arg=p.parse_args()
    for k in arg.cases:
        if paused():break
        g=detection(k,arg.freeze)
        if arg.pixels:survey(g,k,arg.inject,arg.scan)
        else:pointing(g,k,arg.check)
        if arg.check:time.sleep(12)
