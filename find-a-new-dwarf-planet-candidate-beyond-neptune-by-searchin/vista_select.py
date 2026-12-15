"""Select pawprint detections without looking at the positions in the catalogs."""
from vista_source import *
from four_collect import load
from orbit import Fit
from ztf_extra import cols
import json
targets=['2014 QS441','2013 TV158','031-6938','031-1','031-8056']
def solution(key):
    s,a,b=load('deepmix')
    r=a[a.ref==key].iloc[0]
    d=b[b.ref==key].sort_values('mjd')
    f=Fit(d.mjd,'W84',d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].values.astype(float))
    return d,f
def choose(key):
    if key.startswith('031'):
        x,g=solution(key)
        d=lists()
        d=d[(d.s_ra.between(49,56))&(d.minutes<19)].copy()
        d['row']=d.index
        d['gap']=np.min(abs(d.mjd.values[:,None]-x.mjd.to_numpy()),axis=1)
        rd,c,_=g.predict(d.mjd.values,site)
        d['ra'],d['dec']=rd.T
        d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        d['V']=x.V.median()
        d=d[(d.sigma<.42)&(d.gap>2.)].copy()
    else:
        b=pd.read_csv(home/'VIDEO-known.csv')
        d=b[(b.minutes<19)&b.name.str.endswith(key)].copy()
        d['sigma']=0.
    # Estimated centers, calibrated from pilot VIDEO row 14171.
    # The actual WCS and margins must still be checked after download.
    x=(d.ra-d.s_ra)*np.cos(np.deg2rad(d.s_dec))
    y=d.dec-d.s_dec
    sx=np.array([.412,.137,-.137,-.412])
    sy=np.array([.552,.184,-.184,-.552])
    xx=abs(x.to_numpy()[:,None]-sx)
    yy=abs(y.to_numpy()[:,None]-sy)
    d['ccd']=1+np.argmin(xx,axis=1)+4*np.argmin(yy,axis=1)
    d['edge']=.097-np.maximum(xx.min(axis=1),yy.min(axis=1))
    d['score']=d.abmaglim-.53*d.s_resolution-2*d.sigma+np.minimum(.16,4*d.edge)-d.access_estsize/55000
    d=d[(d.edge>.013)&(d.s_fov<1.86)&d.abmaglim.notna()&(d.access_estsize<18000)].copy()
    d=d.sort_values('score',ascending=False).drop_duplicates('day')
    return d.assign(target=key)
def plan():
    a=pd.concat([choose(key) for key in targets],ignore_index=True)
    a.to_csv(home/'checks.csv',index=False)
    print(a.target.value_counts())
    print(a.groupby('target').head(3)[['target','row','mjd','filter','edge','ccd','abmaglim','V','sigma']].round(3).to_string(index=False))
def gather(n):
    a=pd.read_csv(home/'checks.csv')
    failures=0
    for j in range(n):
        for key in targets:
            d=a[a.target==key]
            if len(d)<=j:continue
            r=d.iloc[j]
            if (home/'stop').exists() or (ROOT/'halt').exists():return
            f=home/'sources'/(r.dp_id.replace(':','_')+'.fits.gz')
            if f.exists():continue
            print('request',key,r.row,r.dp_id,flush=True)
            try:
                fetch(r)
                failures=0
            except (ValueError,requests.RequestException) as e:
                print(type(e).__name__,str(e)[:130],flush=True)
                failures+=1
                if failures>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(29+60*failures)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--gather',type=int)
    a=p.parse_args()
    if a.gather is not None:gather(a.gather)
    else:plan()
