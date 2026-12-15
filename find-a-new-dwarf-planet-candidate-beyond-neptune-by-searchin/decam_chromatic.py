"""Link NSC sources whose different-color visits were merged into a single catalog object."""
from decam_async import *
import parallax3 as pa
from sky import AS,vec,norm
from ztf_extra import build,match,cols
from known import Catalog
from itertools import combinations
from scipy.spatial import cKDTree
from orbit import Fit
import warnings
colors=dict(g=-.43,r=.30,i=.54,z=.68,vr=.10)
def choose(group,ex,t):
    first=np.searchsorted(t,group.mjd-group.deltamjd-.00001)
    last=np.searchsorted(t,group.mjd+group.deltamjd+.00001,side='right')
    z=ex.iloc[first:last]
    choices=z[(norm(vec(z.ra,z.dec)-vec(group.ra,group.dec))*AS<1.22*3600)]
    if len(choices)<group.ndet or len(choices)>35:return
    a=choices.mjd.to_numpy()
    ids=[]
    times=[]
    for i,u in enumerate(a):
        # First and last start times set the time span.
        for j in np.flatnonzero(abs(a-u-group.deltamjd)<.000007):
            if j-i+1<group.ndet or j-i>16:continue
            for q in combinations(range(i+1,j),group.ndet-2):
                k=[i]+list(q)+[j]
                if abs(np.mean(a[k])-group.mjd)>.000006:continue
                h=choices.iloc[k]
                bands=set(h['filter'].str.lower())
                if len(bands)<2 or not set(group.bands.split())<=bands:continue
                if len(ids):return
                ids=h.expnum.to_list()
                times=h.mjd+h.exptime/172800.
                seeing=h.fwhm.mean()
    if ids:return dict(id=group.id,exposures=' '.join(map(str,ids)),mid=times.mean(),span=np.ptp(times),seeing=seeing)
def select(d,ex):
    d=d.copy()
    mags=d[[b+'mag' for b in colors]].to_numpy()
    sig=d[[b+'err' for b in colors]].to_numpy()
    good=(mags>=15.5)&(mags<=24.1)&(sig<.231)
    v=np.where(good,mags+np.array(list(colors.values())),np.nan)
    d['V']=np.nanmedian(v,axis=1)
    d['width']=np.nanmax(v,axis=1)-np.nanmin(v,axis=1)
    d['bands']=[' '.join(np.array(list(colors))[r]) for r in good]
    d['err']=np.nanmedian(np.where(good,sig,np.nan),axis=1)
    t=ex.mjd.to_numpy()
    rows=[]
    for p in d.itertuples():
        z=choose(p,ex,t)
        if z:rows.append(z)
    if not rows:return pd.DataFrame()
    x=d.merge(pd.DataFrame(rows),on='id',validate='one_to_one')
    x['start']=x.mjd
    x['mjd']=x.mid
    x['night']=x.mjd.astype(int)
    x['selected']=(x.width<.92)&(x.fwhm/x.seeing).between(.50,1.79)&(x.bsemi>.58*x.asemi)
    # No speed estimate is available within a merged group. Disable the rate penalty.
    x['vx']=x['vy']=x['lever']=x['rms']=0.
    return x.sort_values(['mjd','id']).reset_index(drop=True)
def process(i,ex,lib,source=None,dest=work):
    w=dest/f'{i:03d}'
    w.mkdir(exist_ok=True)
    if source is None:
        r=plan().loc[i]
        b=pd.read_csv(file(adql(r)))
    else:r,b=source
    center=(r.ra,r.dec)
    x=select(b,ex)
    print('field',i,'rows',len(b),'timed',len(x),flush=True)
    if not len(x):return
    x['broad']=x.selected
    x['selected']=x.broad&(x.width<.55)&(x['flags']==0)&(x.bsemi>.68*x.asemi)&(x.fwhm/x.seeing).between(.67,1.46)
    x.to_csv(w/'positions.csv.gz',index=False)
    d=x[x.selected].copy().reset_index(drop=True)
    counts=dict(field=i,raw=len(b),timed=len(x),selected=len(d),nights=d.night.nunique(),represented=int(d.ndet.sum()))
    print(counts,flush=True)
    if len(d)<3:return
    if len(d)>1650:raise ValueError('split this region before searching')
    h,n=pa.search(lib[0],d,np.ones(len(d)),center,'W84',w,low=38.,high=950.,span=3060.,Hlim=5.15)
    stats=dict(counts=n.tolist(),refined=0,hits=[0]*9)
    print('profiles',n.tolist(),flush=True)
    if len(h):
        a=pa.translate(h,d,center,'W84')
        stats['refined']=len(a)
        if len(a):
            a['l']=a.k
            a['V']=np.median(d.V.to_numpy()[a[pa.keys3].to_numpy(int)],axis=1)
            a.to_csv(w/'seeds.csv.gz',index=False)
            z,tests=match(lib[1],x,a,(*center,2.),w,window=2700.,station='W84',seeds=d)
            stats['tests']=tests.tolist()
            if len(z):
                z['dV']=abs(a.V.to_numpy()[z.trial]-x.V.to_numpy()[z.member])
                z=z[(z.sep<1.65)&(z.dV<1.1)].copy()
                stats['hits']=z.groupby('control').size().reindex(range(9),fill_value=0).to_list()
                z.to_csv(w/'hits.csv',index=False)
    print(stats,flush=True)
    (w/'stats.json').write_text(json.dumps(dict(**counts,**stats),default=int))
def run(minutes):
    ex=all_visits()
    lib=(pa.library(work),build(work))
    end=time.monotonic()+minutes*60
    while True:
        for i,r in plan().iloc[:65].iterrows():
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if (work/f'{i:03d}'/'stats.json').exists() or not file(adql(r)).exists():continue
            process(i,ex,lib)
        if time.monotonic()>end:return
        time.sleep(58)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
