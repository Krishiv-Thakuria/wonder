"""Search previous and adjacent observing windows along the new short arcs."""
from xmm_paths import *
from rubin_patch import request,fetch
from types import SimpleNamespace

def query(g,lo,hi,pad=.035,floor=500):
    t=np.linspace(lo,hi,91)
    rd,c,_=g.predict(t,'X05')
    x,y=rd.mean(axis=0)
    r=round(np.max(AS*norm(vec(*rd.T)-vec(x,y)))/3600.+pad,4)
    assert r<2.
    print('query',lo,hi,round(x,5),round(y,5),r,flush=True)
    sql=request(SimpleNamespace(ra=x,dec=y,mjd=61080.),r)
    sql=sql.replace('61000.000000 AND 61160.000000',f'{lo:.6f} AND {hi:.6f}').replace('l.psfflux>620',f'l.psfflux>{floor}')
    a=fetch(sql)
    if len(a)>=129999:raise ValueError('response limit')
    if not len(a):return a
    b=a.drop_duplicates('measurement_id').copy()
    b['utc']=Time(b.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
    b['mag']=31.4-2.5*np.log10(b.psfflux)
    b['V']=b.mag+b.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return at(g,b)

def run():
    folder=xmm/'epoch'
    folder.mkdir(exist_ok=True,parents=True)
    failure=0
    for lo,hi in [(60935.,61037.),(61298.,61340.),(61340.,61390.),(61037.,61095.),(60860.,60935.)]:
        for k in (0,1):
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            p=folder/f'{k}-{int(lo)}'
            if p.with_suffix('.json').exists():continue
            d,r=read(k)
            g=force(d,r)
            try:
                a=query(g,lo,hi)
                z=a[(a.dist<4.5*a.sigma+2.)&(abs(a.V-d.V.median())<1.33)] if len(a) else a
                n=0
                if len(z):
                    z.to_csv(p.with_suffix('.csv'),index=False)
                    n=sum(~z.measurement_id.isin(d.measurement_id))
                    print(z[['utc','V','dist','sigma','ssobjectid']].sort_values('dist').round(4).head(3).to_string(index=False))
                s=dict(k=k,lo=lo,hi=hi,rows=len(a),near=len(z),new=n)
                p.with_suffix('.json').write_text(json.dumps(s))
                print('result',s,flush=True)
                failure=0
            except Exception as e:
                failure+=1
                print(type(e).__name__,str(e)[:120],flush=True)
                if failure>=3 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
            time.sleep(36+65*failure)

if __name__=='__main__':run()
