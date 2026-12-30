"""Conditional search efficiency for opaque, circular transits in real SAP."""
import argparse,json,time
import numpy as np
import pandas as pd
from astropy.constants import GM_sun, R_sun, R_earth
from scan import read,dump,C,O,sample
from periodic import prepare,fold

RADII=(.25,.5,.75,1.,1.5,2.)
RUN=O/'disks'
RUN.mkdir(exist_ok=True)


def systems():
    d=sample().copy()
    # Radius in meters from catalog hydrogen-atmosphere mass and log g (cgs).
    d['radius']=np.sqrt(GM_sun.value*d.MassH/(.01*10**d.loggH))
    d=d[d.MassH.between(.3,1.35)&(d.radius/R_sun.value).between(.006,.025)&(d.RUWE<1.4)]
    return d


def overlap(distance,k):
    # Exact area of overlap in units of the projected stellar area.
    r=np.asarray(distance)
    a=np.zeros_like(r,dtype=float)
    a[r<=abs(1-k)]=min(1,k*k)
    edge=(r>abs(1-k))&(r<1+k)
    z=r[edge]
    u=np.arccos(np.clip((z*z+1-k*k)/(2*z),-1,1))
    v=np.arccos(np.clip((z*z+k*k-1)/(2*z*k),-1,1))
    a[edge]=(u+k*k*v-z*np.sin(u))/np.pi
    return np.clip(a,0,1)


def draw(star):
    # Consistent phase and period across all sectors and TIC aliases of
    # this Gaia source. Reuse the draw of chord percentile across radii.
    random=np.random.default_rng([92741,int(star.GaiaEDR3)])
    period=np.exp(random.uniform(np.log(.2),np.log(2.3)))
    epoch=3700.+period*random.uniform()
    chord=random.uniform()
    semimajor=(GM_sun.value*star.MassH*(period*86400/(2*np.pi))**2)**(1/3.)
    return period,epoch,chord,semimajor/star.radius


def model(t,star,radius,steps=24):
    p,t0,u,a=draw(star)
    k=radius*R_earth.value/star.radius
    b=u*(1+k)
    # z^2 = b^2 + (a^2 - b^2) sin^2(2 pi dt/P) on the near side.
    angle=np.arcsin(np.sqrt(((1+k)**2-b*b)/(a*a-b*b)))
    width=p*angle/np.pi
    dt=(t-t0+p/2)%p-p/2
    ix=abs(dt)<=width/2+1/1440.
    offset=((np.arange(steps)+.5)/steps-.5)/720.
    theta=2*np.pi*(dt[ix,None]+offset)/p
    z=np.sqrt(b*b+(a*a-b*b)*np.sin(theta)**2)
    f=np.zeros_like(t,dtype=float)
    f[ix]=overlap(z,k).mean(axis=1)
    return f,dict(radius=radius,minutes=width*1440,p=p,t0=t0,b=b,
                    p_transit=(1+k)/a,chord=u,k=k)


def trial(star):
    m,t,cad,ok,f,e=read(C/'lc'/star.product)
    if ok.sum()<500 or not 0<m['crowd']<=1:return []
    level=np.median(f[0,ok])*m['crowd']
    if level<=0:return []
    # Relate the nominal cadence grid to BTJD using a linear fit. This
    # accounts for the leading barycentric drift over this sector.
    slope,zero=np.polyfit(cad[ok]-cad[0],t[ok],1)
    mid=np.mean(t[ok])
    out=[]
    for radius in RADII:
        loss,rec=model(t[ok],star,radius)
        y=f.copy()
        y[0,ok]-=level*loss
        r=fold(prepare(t,cad,ok,y,e))[:,0]
        score,period,j,k,n=r[r[:,0].argmax()]
        P=rec['p']
        detected=2*period*slope
        drift=abs(detected/P-1)*np.ptp(t[ok])*1440
        # First put a predicted center near midsector. The extra half
        # cadence offsets the time at the left edge of the first bin.
        tc=zero+(2*j+k-.5)*slope
        tc+=np.rint((mid-tc)/detected)*detected
        phase=abs((tc-rec['t0']+P/2)%P-P/2)*1440
        match=bool(score>=8 and drift<4 and phase<4)
        out.append(dict(tic=star.tic,gaia=str(star.GaiaEDR3),sector=star.sector,
                Tmag=star.Tmag,crowd=m['crowd'],**rec,max_loss=loss.max(),score=score,
                peak=detected,phase=phase,drift=drift,recovered=match))
    return out


def collect(d):
    rows=[]
    for name in d['product']:
        path=RUN/(name+'.json')
        if path.exists():rows.extend(json.loads(path.read_text()))
    df=pd.DataFrame(rows)
    df.to_csv(O/'disk_injections.csv',index=False)
    print(len(df),'injections',df.gaia.nunique(),'stars',flush=True)
    return df


def checks():
    assert np.allclose(overlap([0,.25,1.5,2.],.5),[.25,.25,0,0])
    assert np.allclose(overlap([0,1,2],1),[1,2/3-np.sqrt(3)/(2*np.pi),0])
    assert np.allclose(overlap([0,.75,3],2),[1,1,0])
    rows=[]
    for star in systems().drop_duplicates('GaiaEDR3').iloc[::20].itertuples():
        t=draw(star)[1]+np.linspace(-8,8,65)/1440
        for radius in RADII:
            z,a=model(t,star,radius,24)
            v,b=model(t,star,radius,480)
            assert 0<a['p_transit']<1 and a['minutes']>0
            rows.append(np.max(abs(z-v)))
    print('24 versus 480 samples per cadence. Maximum absolute discrepancy',max(rows))
    assert max(rows)<.01


def run(d,watch=False):
    start=time.monotonic()
    for i,obs in enumerate(d.itertuples(),1):
        path=RUN/(obs.product+'.json')
        if path.exists():continue
        while watch and not (C/'lc'/obs.product).exists():time.sleep(10)
        if not (C/'lc'/obs.product).exists():continue
        dump(trial(obs),path)
        if i<=3 or i%50==0:print(i,round(time.monotonic()-start,2),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true')
    ap.add_argument('--summarize',action='store_true')
    args=ap.parse_args()
    checks()
    d=systems()
    print(len(d),'products from',d.GaiaEDR3.nunique(),'stars',flush=True)
    if not args.summarize:run(d,args.watch)
    collect(d)
