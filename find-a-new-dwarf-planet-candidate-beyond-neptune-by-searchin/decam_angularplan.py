"""Rank multi-season regions by sequences of exposures capable of resolving slow motion."""
from decam_angular import *
from sky import lonlat,unit
def select(ex):
    x=ex[(abs(ex.glat)>8)&(abs(ex.elat)<50)&(ex.nmeas>3500)&(ex.fwhm<1.78)&(ex.depth95>21.45)].reset_index(drop=True)
    t=x.mjd.to_numpy()
    u=vec(x.ra,x.dec)
    keep=np.zeros(len(t),dtype=bool)
    same=keep.copy()
    for j in range(1,23):
        h=24*(t[j:]-t[:-j])
        a=np.flatnonzero((h>.15)&(h<1.65))
        b=a[AS*norm(u[a]-u[a+j])<4200]
        keep[b]=True
        identical=x['filter'].to_numpy()[b]==x['filter'].to_numpy()[b+j]
        same[b[identical]]=True
    return x[keep].assign(same=same[keep],night=(t[keep]-.6).astype(int)).reset_index(drop=True)
def rank(ex,r=3.9):
    x=select(ex)
    v=vec(x.ra,x.dec)
    tree=cKDTree(v)
    ids=np.unique(np.round(v*64).astype(int),axis=0,return_index=True)[1]
    res=[]
    for k in ids:
        j=tree.query_ball_point(v[k],(r-.5)*3600/AS)
        if len(j)<10:continue
        z=x.iloc[j]
        times=z.mjd.to_numpy()
        seasons=np.floor((times-times.min()+90.)/365.25).astype(int)
        nights=z.night.nunique()
        yr=np.unique(seasons)
        if len(yr)<3 or nights<5:continue
        a=np.bincount(seasons)
        per=np.minimum(a,18.)**.62
        score=(per.sum()-per.max()*.86)*(1.+.34*np.mean(z.same))*np.log1p(nights)
        score*=np.clip(np.median(z.depth95)-21.1,.65,2.65)*np.exp(-.018*abs(x.elat[k]))
        res.append(dict(k=k,ra=x.ra[k],dec=x.dec[k],elat=x.elat[k],glat=x.glat[k],radius=r,score=score,total=len(j),same=z.same.sum(),nights=nights,seasons=len(yr)))
    prior=[vec(173.,-4.6)]
    rows=[dict(ra=173.,dec=-4.6,radius=r)]
    for a in sorted(res,key=lambda h:-h['score']):
        p=v[a['k']]
        if AS*min(norm(np.array(prior)-p))<1.44*r*3600:continue
        prior.append(p)
        rows.append(a)
    return pd.DataFrame(rows)
def plan():
    work.mkdir(exist_ok=True)
    dest=work/'plan.csv'
    if not dest.exists():rank(all_visits()).to_csv(dest,index=False)
    return pd.read_csv(dest)
def run(start,end):
    d=plan()
    failures=0
    for i,r in d.iloc[start:end].iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if (work/f'{i:04d}'/'raw.csv.gz').exists():continue
        if sum(x.stat().st_size for x in work.glob('*/raw.csv.gz'))>162e6:return
        try:
            field(i,r.ra,r.dec,r.radius)
            failures=0
        except (ValueError,requests.RequestException) as e:
            print('field error',i,str(e)[:126],flush=True)
            if getattr(getattr(e,'response',None),'status_code',None) in (401,403,429):return
            failures+=1
            if failures>=2:return
        time.sleep(106+failures*84)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=1)
    p.add_argument('--stop',type=int,default=0)
    a=p.parse_args()
    d=plan()
    print(len(d),d.head(12).round(2).to_string(),flush=True)
    if a.stop:run(a.start,a.stop)
