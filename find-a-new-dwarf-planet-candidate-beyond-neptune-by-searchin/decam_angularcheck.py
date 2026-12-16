"""Compare catalog motion with independent fits to exposure-level astrometry."""
from decam_angularrate import *
from canfind_validate import rate
from decam_colortest import timed
from orbit import Fit
from sky import elements
from scipy.stats import chi2
def load(w,ex):
    m=pd.read_csv(w/'measure.csv.gz')
    m=m[m.exposure.isin(ex.exposure)]
    z=timed(m,ex)
    a=pd.read_csv(w/'targets.csv').set_index('id')
    rows=[]
    index=ex.set_index('exposure')
    for name,b in z.groupby('objectid'):
        t=a.loc[name]
        if len(b)!=t.ndet or not b.expnum.is_unique:continue
        h=rate(b,index)
        if h is None:continue
        h.update(id=name,pvx=t.vx,pvy=t.vy,pmerr=t.err,psig=t.sig,
            mismatch=np.hypot(h['vx']-t.vx,h['vy']-t.vy),bands=t.bands)
        rows.append(h)
    q=pd.DataFrame(rows)
    return q,z
def assess(w,ex):
    q,z=load(w,ex)
    if not len(q):print('no matched exposures');return
    q=q.sort_values('sig',ascending=False)
    q.to_csv(w/'verified.csv',index=False)
    b=q[(q.smooth<4)&(q.sig>3.)&(q.rate_loss<2.8)&(q.spread<1.4)]
    print('complete',len(q),'match',np.percentile(q.mismatch,[25,50,75]),'compatible',len(b),'width',sum(b.width),'bright allowed',sum(b.hmin<5.8),flush=True)
    cols=['id','n','bands','mjd','V','vx','vy','mismatch','sig','smooth','lo','hi','hmin','spread','flags']
    print(b[cols].head(21).round(3).to_string(index=False))
    if not (w/'seeds.csv.gz').exists():return
    a=pd.read_csv(w/'seeds.csv.gz')
    rows=[]
    for i,r in a.iterrows():
        ids=r.ids.split()
        d=q[q.id.isin(ids)]
        if len(d)!=3:continue
        y=z[z.objectid.isin(ids)]
        f=Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=r.epoch,limits=(55000.,62000.))
        try:f.solve(r[pa.cols].to_numpy(float))
        except (np.linalg.LinAlgError,ValueError):continue
        el=elements(f.state)
        prob=chi2.sf(f.chi2,2*len(y)-6)
        row=dict(trial=i,n=len(y),ids=r.ids,p=prob,epoch=r.epoch,rms=f.rms,max=max(norm(f.res)),H=y.V.median()-10*np.log10(el['r']),
                 dV=np.ptp(d.V.to_numpy()),smooth=d.smooth.max(),power=(d.sig**2).sum(),weak=min(d.sig),width=all(d.width),**el,**dict(zip(pa.cols,f.state)))
        rows.append(row)
    print('complete trials',len(rows),flush=True)
    if not rows:return
    out=pd.DataFrame(rows).sort_values('p',ascending=False)
    out.to_csv(w/'orbits.csv',index=False)
    print(out[['trial','n','p','rms','max','r','H','dV','smooth','power','weak','width','e','q']].head(12).round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',type=int)
    ex=all_visits()
    for i in p.parse_args().fields:assess(work/f'{i:04d}',ex)
