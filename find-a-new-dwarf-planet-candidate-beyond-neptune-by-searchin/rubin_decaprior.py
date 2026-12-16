"""Check Rubin and DECam endpoints independently against catalogued orbits."""
from rubin_decacross import *
from decam_transferfit import raw,measure,timed,known,all_visits,Catalog
from proximity import state
from orbit import Gravity,Fit
from sky import elements
from scipy.stats import chi2
import hashlib
def inputs(p):
    a=pd.read_csv(p/'decam.csv.gz')
    b=pd.read_csv(p/'rubin.csv.gz')
    c=pd.read_csv(p/'matches.csv.gz')
    return a,b,c

def decam(p,a,c,live):
    ex=all_visits()
    targets=a.loc[sorted(c.decam.unique())]
    names=set(targets.id)
    m=raw(names)
    parts=[m]
    for f in sorted(out.glob('*/measure.csv.gz')):
        x=pd.read_csv(f)
        parts.append(x[x.objectid.isin(names)])
    missing=targets[~targets.id.isin(pd.concat(parts).objectid)]
    print('required',len(names),'missing',len(missing),flush=True)
    if len(missing) and live:
        for j in range(0,len(missing),82):
            if stop():return
            d=missing.iloc[j:j+82]
            key=hashlib.sha256(' '.join(d.id).encode()).hexdigest()[:12]
            w=out/('group-'+key)
            w.mkdir(exist_ok=True)
            y=measure(d,w)
            if y is None:break
            parts.append(y)
            if j+82<len(missing):time.sleep(112)
    m=pd.concat(parts,ignore_index=True).drop_duplicates('measid')
    x=timed(m[m.exposure.isin(ex.exposure)],ex)
    x['ratio']=x.fwhm/ex.set_index('exposure').fwhm.loc[x.exposure].to_numpy()
    x=x.assign(code='W84')
    k=known(x,set(x.objectid),Catalog())
    k.to_csv(p/'known-d.csv',index=False)
    x.to_csv(p/'observations.csv.gz',index=False)
    print('measured',x.objectid.nunique(),'identified',sum(k.worst<1.5),flush=True)
    return x,k
def rubin(p,b,c):
    cat=Catalog()
    x=pd.read_csv(out/'exposures.csv.gz').set_index('key')
    parts=[]
    rows=[]
    g=Gravity(55000.,62000.)
    for i in sorted(c.rubin.unique()):
        r=b.loc[i]
        y=x.loc[list(map(int,r['keys'].split()))].copy()
        y['mjd']=y.utc
        y=y.assign(code='X05',group=i)
        parts.append(y)
        name,dist=cat.near(r.mjd,'X05',r.ra,r.dec,1)[0]
        worst=np.nan
        if dist<200:
            j=np.flatnonzero(cat.name==name).item()
            f=Fit(y.mjd,'X05',y.ra,y.dec,y.sig,epoch=cat.t[j])
            f.g=g
            gap=AS*norm(f.evaluate(state(cat,j),f.t,f.obs)[0]-f.v)
            worst=np.max(gap)
        rows.append(dict(rubin=i,name=name,rough=dist,worst=worst,n=r.n))
    d=pd.DataFrame(rows)
    y=pd.concat(parts,ignore_index=True)
    y.to_csv(p/'alerts.csv.gz',index=False)
    d.to_csv(p/'known-r.csv',index=False)
    print('Rubin groups',len(d),'matched',sum(d.worst<1.),d[d.worst<1.].name.value_counts().head(12).to_dict(),flush=True)
    return y,d
def prepare(label,live=False):
    p=out/label
    a,b,c=inputs(p)
    y,d=rubin(p,b,c)
    x,k=decam(p,a,c,live)
    c['id']=a.id.loc[c.decam].to_numpy()
    c['D']=c.id.map(k[k.worst<1.5].set_index('id').name)
    c['R']=c.rubin.map(d[d.worst<1.].set_index('rubin').name)
    c['rank']=.18*(c.rate1**2+c.rate2**2)+.50*(c.H1+c.H2)-.45*np.log(a.sig.loc[c.decam].to_numpy()*b.sig.loc[c.rubin].to_numpy())
    c['trial']=c.index
    c.to_csv(p/'tagged.csv.gz',index=False)
    print(pd.crosstab(c.D.notna(),c.R.notna()),flush=True)
    print('shared',sum(c.D==c.R),'strong',sum(c.D.isna()&c.R.isna()&((c.H1+c.H2)<11.8)),flush=True)
if __name__=='__main__':prepare(sys.argv[1],'--live' in sys.argv)
