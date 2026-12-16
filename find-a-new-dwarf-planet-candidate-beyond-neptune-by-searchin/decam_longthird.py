"""Use independent epochs to test alternative links to historical tracklets."""
from decam_fragmentcov import *
from decam_longstay import area
from decam_colorblind import retrieve
from decam_pairtractor import match,retrieve as tractor

def origin(p,r):
    x=pd.read_csv(p/'motion.csv').assign(code='W84')
    b=pd.read_csv(p/'itf.csv',dtype={'code':str}).assign(sig=.27)
    z=pd.concat([x,b[b.name.str.strip()==r['name']]],ignore_index=True)
    f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=tdb(x.mjd.to_numpy()).mean(),limits=(51000.,63000.)).solve(r[statecols].to_numpy(float))
    return f,z

def compare_epochs(p,f):
    v=elements(f.state)
    print(p.name,'RMS',f.rms,'orbit',np.round([v[k] for k in ('a','q','inc','e','r')],5),flush=True)
    b=pd.read_csv(p.parent/'itf.csv',dtype={'code':str}).assign(sig=.27)
    h=distance(f,b[b.name.str.strip()!=p.name])
    print('nearest other entry',h.score.min(),h.sep.min(),flush=True)
    paths=sorted(p.parent.glob('unseen-*.csv.gz'))
    if not paths:return
    z=pd.concat([pd.read_csv(w) for w in paths]).drop_duplicates('measid')
    if not len(z):return
    y=timed(z,pd.read_csv(p.parent/'visits.csv')).assign(code='W84')
    z=distance(f,y)
    print(z[['objectid','expnum','V','sep','major','minor','score']].head(3).round(3).to_string(index=False),flush=True)
    return z

def run():
    p=area/'0'/'118320_10129'/'broad'
    v=pd.read_csv(p/'priorfits.csv')
    ex=all_visits()
    for _,r in v.sort_values('total').iterrows():
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        w=p/r['name']
        w.mkdir(exist_ok=True)
        f,z=origin(p,r)
        compare_epochs(w,f)
        d=plan(f,z,ex)
        if not len(d):continue
        q=w/'predictions'
        fetch(q,d)
        if (q/'measure.csv.gz').exists():
            y=check(f,q,ex)
            a=retest(f,z,y)
            a.to_csv(q/'tested.csv',index=False)
        time.sleep(108)
def background(p):
    m=pd.read_csv(p/'unseen-0.csv.gz')
    t=m[m.objectid=='118832_11259']
    x=pd.concat([t,pd.read_csv(p/'motion.csv')]).groupby('objectid')[['ra','dec','mjd']].mean().rename_axis('name').reset_index()
    a=retrieve(x,p/'bystanders.csv.gz',.004)
    d=AS*norm(vec(a.ra,a.dec)[:,None]-vec(x.ra,x.dec))
    a['gap']=d.min(axis=1)
    a['target']=x.name.to_numpy()[d.argmin(axis=1)]
    h=a[a.gap<3.].copy()
    print(h[['id','target','gap','mjd','deltamjd','ndet','gmag','rmag','imag','zmag']].round(4).to_string(index=False),flush=True)
    time.sleep(102)
    if (ROOT/'halt').exists():return
    q=tractor(x,p/'three.csv')
    if len(q):match(x,q)
    time.sleep(108)
    if (ROOT/'halt').exists():return
    w=p/'background'
    w.mkdir(exist_ok=True)
    if h.ndet.sum()<1700:measure(h,w)
if __name__=='__main__':run()
