"""Rank one-opposition matches by forward modeling observations near their measured arc.
The ephemeris samples are only a search filter and never evidence of an observation.
"""
from decam_angulargraph import *
from known import DATA,tdb,dt,lonlat,observer
from proximity import state
from orbit import Fit
def epochs():
    raw=[l for l in open(DATA/'Distant.txt') if len(l)>=103]
    dates=[]
    for line in raw:
        arc=line[126:136].strip().split()
        try:
            if len(arc)!=2 or arc[1] not in ['day','days']:raise ValueError
            t=dt.datetime.strptime(line[194:202],'%Y%m%d').date()
            dates.append([(t-dt.date(1858,11,17)).days+.4,float(arc[0])])
        except ValueError:dates.append([np.nan,np.nan])
    return np.asarray(dates).T
def rank(y,c,last,span,radius=3.8,site='W84'):
    t=y.mjd.to_numpy()
    v=c.approx(float(tdb(t[0])),observer(t[:1],site)[0])
    d=AS*norm(v-vec(y.ra.iloc[0],y.dec.iloc[0]))
    good=(span>1)&(span<370)&(last>54000)&(c.a>18)&(d<radius*3600)
    rows=[]
    for j in np.flatnonzero(good):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        z=state(c,j)
        b=np.linspace(last[j]-span[j],last[j],5)
        loc=Fit(b,'500',np.zeros(5),np.zeros(5),.15,epoch=c.t[j])
        u=loc.evaluate(z,loc.t,loc.obs)[0]
        ra,dec=lonlat(u)
        code=np.array(['500']*5+[site]*len(t))
        a=Fit(np.r_[b,t],code,np.r_[ra,y.ra],np.r_[dec,y.dec],np.r_[np.full(5,.18),y.sig],epoch=c.t[j])
        try:
            f=a.solve(z)
            el=elements(f.state)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError,RuntimeError):continue
        if el['e']>=1:continue
        rows.append(dict(body=c.name[j],days=span[j],distance=d[j],rms=f.rms,
                    proxy=max(norm(f.res[:5])),source=max(norm(f.res[5:])),chi=f.chi2,r=el['r']))
    if rows:return pd.DataFrame(rows).sort_values('chi')
def run(fields):
    ex=all_visits()
    last,span=epochs()
    c=Catalog()
    assert len(last)==len(c.t)
    summaries=[]
    for i in fields:
        w=work/str(i)
        if not (w/'groups.csv').exists():continue
        a=pd.read_csv(w/'groups.csv')
        m=points(w,ex)
        folder=w/'reverse'
        folder.mkdir(exist_ok=True)
        for h in a[(a.n>=6)&(a.matched==0)&(a.chi<21)&(a.rms<.15)].itertuples():
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            path=folder/f'{h.k}.csv'
            if path.exists():r=pd.read_csv(path)
            else:
                r=rank(m[m.objectid.isin(h.ids.split())],c,last,span)
                if r is None:continue
                r.to_csv(path,index=False)
            b=r.iloc[0]
            print(i,h.k,h.n,len(r),b.body,'arc',b.days,'gap',round(b.distance,1),'joint RMS',round(b.rms,3),'proxy',round(b.proxy,3),'measured',round(b.source,3),flush=True)
            summaries.append(r.head(4).assign(field=i,k=h.k))
    if summaries:pd.concat(summaries).to_csv(work/'reverse.csv',index=False)
if __name__=='__main__':
    run([1007,1010,1016,1024,1009]+[i for i in range(1000,1065) if i not in [1007,1010,1016,1024,1009]])
