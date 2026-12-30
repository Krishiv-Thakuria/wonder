"""Timing of a known magnetic rotator and its blended visual companion."""
import numpy as np
import pandas as pd
from products import filenames
from download import lightcurve
from scan import read,mad
from controls import RESULT,plt,INK,TEAL,ORANGE

TICS=[267166357,267166358]
SECTORS=[12,13,27,39,66,67,93,94]
P0=725.7277
T0=2600.
SPDAY=86400.


def daily(path,stream):
    m,t,c,ok,f,e=read(path)
    t=t[ok]
    y=f[stream,ok].astype(float)
    err=e[stream,ok]
    ang=2*np.pi*SPDAY*(t-T0)/P0
    a=np.column_stack([np.cos(ang),np.sin(ang),np.cos(2*ang),np.sin(2*ang)])
    group=np.floor(t).astype(int)
    out=[]
    for g in np.unique(group):
        mask=group==g
        if mask.sum()<150:continue
        x=np.column_stack([np.ones(mask.sum()),t[mask]-g,a[mask]])
        wt=1/err[mask]
        obs=y[mask]
        for _ in range(2):
            fit=np.linalg.lstsq(x*wt[:,None],obs*wt,rcond=None)[0]
            r=(obs-x@fit)/err[mask]
            wt=(abs(r)<6*max(1,mad(r)))/err[mask]
        out.append(dict(t=np.average(t[mask],weights=wt**2),c=fit[2],s=fit[3],
                        cos2=fit[4],sin2=fit[5],n=(wt>0).sum()))
    return pd.DataFrame(out)


def sectorfit(path,stream):
    d=daily(path,stream)
    # Estimate the mean phase of the fundamental using daily measurements.
    z=(d.c+1j*d.s).to_numpy()
    phi=np.angle(z.mean())/(2*np.pi)
    err=np.std((z*np.exp(-2j*np.pi*phi)).imag,ddof=1)/np.sqrt(len(z))/abs(z.mean())/(2*np.pi)
    return dict(t=d.t.mean(),days=len(z),n=d.n.sum(),phase=phi,err=err,
                amp=abs(z.mean()),harm=abs((d.cos2+1j*d.sin2).mean()))


def clockfit(d,order=1):
    # The literature period locates a branch of the cycle count. Verify
    # uniqueness against other frequencies before trusting the result.
    t=(d.t.to_numpy()-T0)/1000
    y=d.phase.to_numpy()
    sig=d.err.to_numpy()
    A=np.vander(t,N=order+1,increasing=True)/sig[:,None]
    coef=np.linalg.lstsq(A,y/sig,rcond=None)[0]
    oc=(y/sig-A@coef)*sig
    q=((oc/sig)**2).sum()
    cov=np.linalg.inv(A.T@A)*max(1.,q/(len(d)-len(coef)))
    p=1/(1/P0-coef[1]/(1000*SPDAY))
    perr=np.sqrt(cov[1,1])*p**2/(1000*SPDAY)
    return coef,oc,q,p,perr,cov


def main():
    rows=[]
    for sec in SECTORS:
        files=filenames(sec)
        for tic in TICS:
            name=files[tic]
            path=lightcurve(name)
            for j in range(2):
                rows.append(dict(tic=tic,sector=sec,stream=['SAP','PDCSAP'][j],
                                 product=name,**sectorfit(path,j)))
    df=pd.DataFrame(rows)
    print(df.query('stream=="SAP"')[['tic','sector','t','phase','err','amp','harm']].round(6).to_string(index=False))
    return df


if __name__=='__main__':
    frame=main()
    frame.to_csv(RESULT/'spin.csv',index=False,float_format='%.11g')
