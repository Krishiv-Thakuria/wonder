"""Repeat the June astrometry reconstruction and independent tests of the May forecasts."""
from decam_juneall import *
from decam_maycal import summary,forecast,labels
import shutil
archive=Path('measurements')/'may-check'
def capture():
    archive.mkdir(exist_ok=True)
    for name in ['204186.npz','204186.csv','ps1-r0.fits','ps1-r.csv','plan.csv','standards.csv','cone0.csv.gz',
            'detail/measure.csv.gz','detail/june/measure.csv.gz','detail/june/sources.csv','detail/ids/measure.csv.gz','detail/ids/sources.csv']:
        p=archive/name
        p.parent.mkdir(exist_ok=True)
        if name=='204186.csv':
            lines=(directory/name).read_text().splitlines()
            p.write_text('\n'.join(line.rstrip() for line in lines)+'\n')
        else:shutil.copyfile(directory/name,p)
    ex=all_visits()
    q=windows(ex,solution('short'))
    ex[ex.expnum.isin(q.expnum)|ex.expnum.isin(plan().expnum)].to_csv(archive/'visits.csv',index=False)
def tests():
    q=pd.read_csv(archive/'cone0.csv.gz')
    f=forecast()
    near=[]
    visits=pd.read_csv(archive/'plan.csv')
    for _,v in f.iterrows():
        w=visits[visits.expnum==v.expnum].iloc[0]
        t=q[q.exposure==w.exposure].copy()
        assert max(abs(t.mjd+w.exptime/172800.-v.mid))<.00001
        for k in labels:
            dist=AS*norm(vec(t.ra,t.dec)-vec(v[k+'ra'],v[k+'dec']))
            b=t.iloc[dist.argmin()]
            near.append(dict(expnum=int(v.expnum),label=k,n=len(t),objectid=b.objectid,measid=b.measid,miss=min(dist),mag=b.mag_auto))
    a=pd.DataFrame(near)
    print('May detections',len(q),flush=True)
    print(a.pivot(index='expnum',columns='label',values='miss').round(4))
    return a
def solve():
    ex=pd.read_csv(archive/'visits.csv')
    d,u,z=individual(archive/'detail',ex)
    result=[]
    for x in [False,True]:
        for k in ['equal','formal']:
            f,h=solve31(d,u,x,k)
            result.append(h.assign(long=x,weight=k))
    print(z.groupby('objectid').mjd.agg(['size','min','max']).round(4))
    x=windows(ex,solution('short'))
    print('searched June visits',len(x),flush=True)
    w=archive/'detail'/'june'
    y=inspect(pd.read_csv(w/'measure.csv.gz'),x)
    close=y[y.miss<.45]
    assert set(close.objectid)=={'142974_71463'} and not set(close.expnum)&set(d.expnum)
    print('alternative group dates',pd.read_csv(w/'measure.csv.gz').query('objectid=="142974_71463"').mjd.to_list())
    return pd.concat(result,ignore_index=True)
def later():
    w=archive/'detail'/'ids'
    d=pd.read_csv(w/'sources.csv')
    raw=pd.read_csv(w/'measure.csv.gz')
    g=solution('long')
    results=[]
    full=set()
    for day,ra,dec,r,x in cones():
        y,c,_=g.predict(x.mid.to_numpy(),'W84')
        v=vec(*y.T)
        gap=AS*norm(vec(d.ra,d.dec)[:,None,:]-v).min(axis=1)
        use=d[(abs(d.mjd-day)<d.deltamjd+1.)&(gap<4.)]
        full.update(use.id)
        h=x.copy()
        h['ra0'],h['dec0']=y.T
        h['center']=AS*norm(v-vec(h.ra,h.dec))/3600.
        b=raw[raw.objectid.isin(use.id)].merge(h[['exposure','mid','ra0','dec0','center']],on='exposure')
        b['distance']=AS*norm(vec(b.ra,b.dec)-vec(b.ra0,b.dec0))
        near=b[b.distance<2.]
        print('2014',day,'objects',len(use),'closest field center',round(min(h.center),3),'within 2 arcsec',len(near),flush=True)
        results.append(near)
    assert set(raw.objectid)==full and len(raw)==d[d.id.isin(full)].ndet.sum()
    b=pd.concat(results,ignore_index=True)
    print(b[['mjd','objectid','measid','flags','distance']].round(4))
    return b
def check(freeze):
    if freeze:capture()
    a=solve()
    b=tests()
    y=later()
    u,h=summary(folder=archive)
    for k,f in dict(residuals=a,nearest=b,near2014=y,scores=u,calibrators=h).items():
        name=archive/(k+'.csv')
        if freeze:f.to_csv(name,index=False)
        else:
            compare=pd.read_csv(name)
            pd.testing.assert_frame_equal(f.reset_index(drop=True),compare,check_dtype=False,check_exact=False,atol=.0005,rtol=1e-6)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    check(p.parse_args().freeze)
