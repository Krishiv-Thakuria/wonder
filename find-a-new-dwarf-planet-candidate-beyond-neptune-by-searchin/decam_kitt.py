"""Compare an unusual Kitt Peak linkage with unused DECam exposures."""
from decam_longthird import *
from decam_angulargraph import work
from decam_colorextra import query
from decam_slowbound import constrained
p=work/'1074'/'group-0'
def model():
    return origin(p,pd.read_csv(p/'priorfits.csv').iloc[0])

def check_dates(f,z,y):
    a=distance(f,y)
    print('evaluated',len(y),'measurements',len(y.expnum.unique()),'images',sum(a.score<4),'inside',flush=True)
    print(a[['objectid','expnum','mjd','V','fwhm','flags','sep','short','long','minor','major','score']].head(8).round(3).to_string(index=False),flush=True)
    return a

def check_more(f,z,ex):
    y=timed(pd.read_csv(p/'measure.csv.gz'),ex).assign(code='W84')
    a=check_dates(f,z,y)
    x=z[z.code=='W84']
    for k,d in y.groupby('objectid'):
        b=pd.concat([x,d],ignore_index=True)
        q=constrained(b,26.,155.,840,29)
        print('2013 arc',k,q[q.delta<9][['r','H','chi','rms','max']].agg(['min','max']).round(4).to_string(),flush=True)
        t=pd.concat([z,d],ignore_index=True)
        h=Fit(t.mjd,t.code.to_numpy(),t.ra,t.dec,t.sig,epoch=f.epoch,limits=(51000.,62400.)).solve(f.state)
        print('with Kitt Peak',h.rms,h.chi2,max(norm(h.res)),elements(h.state)['e'],flush=True)
    return a

def search(f,z,ex):
    w=p/'mb'
    d=pd.read_csv(w/'visits.csv')
    q=pd.read_csv(p/'visits.csv')
    e=q[q.night==56460].copy()
    rd,c,_=f.predict(e.mid.to_numpy(),'W84')
    e['pra'],e['pdec']=rd.T
    e['sig']=1.6
    v=d[d.mid>57000].copy()
    v['sig']=v.sigma
    extra=[]
    groups=[v]+[e.iloc[i:i+6] for i in range(0,len(e),6)]
    for j,b in enumerate(groups):
        dst=w/f'image-{j}.csv.gz'
        live=not dst.exists()
        if (ROOT/'halt').exists() or (work/'stop').exists():break
        if live:
            raw=nsc(query(b).replace('limit 3000','limit 15500'),timeout=239)
            if not raw.startswith(b'mjd,ra,dec') or raw.count(b'\n')>=15500:raise ValueError(raw[:95])
            write(dst,raw)
        y=timed(pd.read_csv(dst),ex).assign(code='W84')
        if len(y):
            assert set(y.expnum)<=set(b.expnum)
            a=check_dates(f,z,y)
            extra.append(a)
            if j==0:a.nsmallest(120,'score').to_csv(w/'top2017.csv',index=False)
        print('batch',j,len(b),len(y),flush=True)
        if live:time.sleep(95)
    if extra:
        a=pd.concat(extra).drop_duplicates('measid')
        a.to_csv(w/'checks.csv.gz',index=False)
if __name__=='__main__':
    f,z=model()
    ex=all_visits()
    if (p/'measure.csv.gz').exists():check_more(f,z,ex)
    search(f,z,ex)
