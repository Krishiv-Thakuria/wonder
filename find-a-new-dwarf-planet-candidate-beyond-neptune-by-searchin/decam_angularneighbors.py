"""Predict the full catalog around each long motion using the whole bound orbit family."""
from decam_angularstitch import *
from canfind_profile import predict,tdb,observer
from canfind_windows import nsc,write
def plan(p,ex):
    x=pd.read_csv(p/'motion.csv')
    e=ex[(abs(ex.mjd-x.mjd.mean())<73)&(AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<9200)].copy()
    e['mid']=e.mjd+e.exptime/172800.
    e['night']=(e.mid-.6).astype(int)
    e['limitV']=e.depth95+e['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    y=e[(abs(e.mid-x.mjd.mean())>.52)&(e.limitV>x.V.median()-1.15)].copy()
    if not len(y):return y
    s=pd.read_csv(p/'family.csv')
    v=predict(s[statecols].to_numpy(),tdb(y.mid.to_numpy())-s.epoch.iloc[0],observer(y.mid.to_numpy(),'W84'))[0]
    ctr=unit(v.mean(axis=0))
    w=y.mid.to_numpy()
    h=rate(x,ex.set_index('exposure'))
    y['pad']=AS*norm(v-ctr).max(axis=0)+2.+3.5*h['err']*24*abs(w-x.mjd.mean())
    y['pra'],y['pdec']=lonlat(ctr)
    y['frac']=(AS*norm(v-vec(y.ra,y.dec))<3830).mean(axis=0)
    y=y[y.frac>0].copy()
    print(p.name,len(y),'visits',y.night.nunique(),'nights',flush=True)
    print(y.groupby('night').agg({'expnum':'size','limitV':'max','frac':'max','pad':'max'}).round(2).to_string())
    return y
def match(p,a):
    x=pd.read_csv(p/'motion.csv')
    s=pd.read_csv(p/'family.csv')
    y=pd.read_csv(p/'plan.csv')
    j=abs(a.mjd.to_numpy()[:,None]-y.mjd.to_numpy()).argmin(axis=1)
    a=a.assign(mid=a.mjd+y.exptime.to_numpy()[j]/172800.,gap=abs(a.mjd-y.mjd.to_numpy()[j]))
    b=a[(a.gap<.005+.8*a.deltamjd)&(a.deltamjd<.38)].copy()
    if not len(b):return b
    v=predict(s[statecols].to_numpy(),tdb(b.mid.to_numpy())-s.epoch.iloc[0],observer(b.mid.to_numpy(),'W84'))[0]
    b['sep']=AS*norm(v-vec(b.ra,b.dec)).min(axis=0)
    b['ratio']=b.sep/(.42+abs(b.mid-x.mjd.mean())*24*.024)
    b['night']=(b.mid-.6).astype(int)
    print(p.name,len(b),'nearest',b.sep.min(),'within',sum(b.ratio<3.6),flush=True)
    print(b.nsmallest(6,'ratio')[['id','ndet','night','sep','ratio']].round(3).to_string(index=False))
    return b.sort_values('ratio')
def query(y):
    terms=[]
    for k,d in y.groupby('night'):
        u=vec(d.pra,d.pdec)
        ctr=unit(u.mean(axis=0))
        ra,dec=lonlat(ctr)
        radius=max(AS*norm(u-ctr)+d['pad'])/3600.
        terms.append(f'(q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},{radius:.8f}) and mjd between {d.mjd.min()-.04:.6f} and {d.mjd.max()+.04:.6f})')
    return 'select id,ra,dec,mjd,deltamjd,ndet,flags from nsc_dr2.object where ('+' or '.join(terms)+') and deltamjd<.38 and ndet<48 limit 25000'
def run():
    ex=all_visits()
    for key in ['117812_12300','119349_8474','118323_14553','118324_18863']:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        p=singles/'stitch'/key
        q=plan(p,ex)
        if not len(q):continue
        q.to_csv(p/'plan.csv',index=False)
        src=singles/key/'objects.csv.gz'
        if src.exists():match(p,pd.read_csv(src))
        f=p/'others.csv.gz'
        if not f.exists():
            raw=nsc(query(q),timeout=190)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=25000:raise ValueError(raw[:100])
            write(f,raw)
            time.sleep(67)
        d=match(p,pd.read_csv(f))
        if len(d):
            b=d[d.ratio<4.5].head(120)
            if len(b) and not (p/'measure.csv.gz').exists():
                measure(b,p)
                time.sleep(80)
if __name__=='__main__':run()
