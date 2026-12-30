"""Independent eclipse timings for two off-target candidates in TESS data."""
from archival import *
import pandas as pd
from scipy.optimize import least_squares,brentq
from controls import RESULT,plt,TEAL,ORANGE,INK

# Empirical starting values from inspecting visit minima. The comparisons
# below split epochs retrospectively, after looking at all sectors.
SEEDS={MONO:(1562.05,29.5904,4.15),REPEAT:(4341.893,2.4578,0.)}


def profile(t,t0,width):
    return np.exp(-.5*abs((t-t0)/width)**2.45)


def fit(t,y,seed,window,w0):
    # Robust symmetric eclipse plus quadratic drift. Cluster residuals in
    # half-hour blocks to estimate the local timing error.
    j=abs(t-seed)<window
    x=(t[j]-seed)/window
    v=y[j]
    if len(x)<12 or sum(abs(t[j]-seed)<w0)<2:return
    dt=np.median(np.diff(t))
    if np.ptp(x)<1.4:return
    scale=max(.05,mad(np.diff(v))/np.sqrt(2))
    amp=max(np.median(v)-np.min(v),scale)
    v=v-np.median(v)
    def residual(b):
        off,slope,quad,h,m,w=b
        return off+slope*x+quad*x**2-h*profile(x*window,m,w)-v
    opt=least_squares(residual,[0,0,0,amp,0,w0],loss='soft_l1',f_scale=scale*2,
           bounds=([-np.inf]*3+[0,-w0,w0*.38],[np.inf]*3+[amp*2,w0,w0*1.8]))
    b=opt.x
    # Sandwich covariance for the robust fit, with a small 2 min floor
    # later for ephemeris weighting. Also refit with other baseline spans.
    J=np.column_stack([(residual(b+z)-residual(b-z))/(2.e-6) for z in np.eye(len(b))*1.e-6])
    r=residual(b)
    wt=1/np.sqrt(1+(r/(2*scale))**2)
    A=J.T@((wt**3)[:,None]*J)
    u=(r*wt)[:,None]*J
    block=np.floor(t[j]*48)
    sums=np.array([u[block==i].sum(axis=0) for i in np.unique(block)])
    V=sums@np.linalg.pinv(A)
    err=np.sqrt(np.sum(V**2,axis=0)*len(V)/max(1,len(V)-1))
    fwhm=2*(2*np.log(2))**(1/2.45)*b[5]
    return dict(center=seed+b[4],error=err[4],depth=b[3],depth_error=err[3],
                hours=fwhm*24,width=b[5],n=len(v),cadence=dt*1440,
                baseline=b[0]+np.median(y[j]),slope=b[1],quad=b[2],
                window=window,trial=seed,rms=mad(r),snr=b[3]/max(mad(r),.01))


def measure(tic,verbose=True):
    t0,p,gap=SEEDS[tic]
    curves={}
    rows=[]
    for s in sorted(DIRECT[tic]+EXTRA[tic]):
        t,y=photometry(tic,s)
        curves[s]=t,y
        for cycle in range(int(np.floor((t.min()-t0)/p)),int(np.ceil((t.max()-t0)/p))+2):
            for secondary,delta in enumerate([0,-gap] if gap else [0]):
                seed=t0+cycle*p+delta
                if seed<t.min() or seed>t.max(): continue
                window={MONO:.45,REPEAT:.26}[tic]
                w0={MONO:.085 if secondary else .066,REPEAT:.035}[tic]
                z=fit(t,y,seed,window,w0)
                if z is None:continue
                alt=fit(t,y,seed,window*1.25,w0)
                shift=abs(alt['center']-z['center']) if alt is not None else 0.
                adopted=max(z['error'],shift,2/1440)
                use=z['snr']>=2.5 and z['depth']>3.*z['depth_error'] and z['hours']>.40 and adopted<.022
                rows.append(dict(aperture=tic,sector=s,cycle=cycle,secondary=secondary,
                              extraction='SAP' if s in DIRECT[tic] else 'FFI',
                              **z,window_change=shift,sigma=adopted,used=use))
    d=pd.DataFrame(rows)
    if verbose:
        print(tic,d.groupby('sector').used.agg(['sum','size']).T)
        print(d[['sector','cycle','secondary','center','error','hours','depth','depth_error','snr','window_change','used']].round(5).to_string(index=False))
    return d,curves


def ephemeris(d,verbose=True):
    X=np.array([np.ones(len(d)),d.cycle]).T
    if d.secondary.sum()>0:X=np.column_stack([X,-d.secondary])
    q=d.used.to_numpy()
    w=1./d.sigma.to_numpy()
    A=(X*w[:,None])[q]
    b=np.linalg.lstsq(A,(d.center*w).values[q],rcond=None)[0]
    residual=d.center-X@b
    chi=np.sum((residual[q]*w[q])**2)
    cov=np.linalg.inv(A.T@A)*max(1,chi/(q.sum()-len(b)))
    if verbose:
        print('elements',b,'errors',np.sqrt(np.diag(cov)),'chi2',chi,'dof',q.sum()-len(b))
        print('timing RMS min',np.sqrt(np.mean(residual[q]**2))*1440)
        if len(b)==3:
            f=b[2]/b[1]
            e=brentq(lambda e:(np.arccos(e)-e*np.sqrt(1-e*e))/np.pi-f,0,1)
            print('phase',f,'edge-on minimum eccentricity',e)
    return b,cov,residual


def report(tic):
    d,curves=measure(tic,verbose=tic==MONO)
    b,cov,r=ephemeris(d)
    d['residual_min']=r*1440
    past=d[d.sector<110]
    z,_,_=ephemeris(past,False)
    pred=z[0]+d.cycle*z[1]-(d.secondary*z[2] if len(z)==3 else 0.)
    d['forecast_min']=1440*(d.center-pred)
    print('late check',d[d.sector>=110][['sector','cycle','center','forecast_min','used']].round(4).to_string(index=False))
    print('summary',len(d),d.used.sum(),d[d.used].groupby('secondary').hours.median())
    return d,curves,b,cov


if __name__=='__main__':
    for k in [MONO,REPEAT]: report(k)
