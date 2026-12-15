"""Sample high southern latitudes and a second strip toward the Galactic plane."""
from rubin_fields_deep import *
from fink_archive import ecliptic
wide=base/'dec_sky'
def fields():
    # Independent pilot chosen at opposition near the XMM-LSS footprint.
    for x,y in centers_deep:
        yield x,y,1.40
    for dy in [-4.,-10.,-18.,-26.,-34.]:
        for ra in [43.,61.,77.,90.,100.,112.,52.,68.,84.,96.,106.,120.,33.,25.,15.,5.]:
            decl=round(float(ecliptic(ra)+dy),5)
            if decl>12.:continue
            yield ra,decl,1.48

def getone(i,floor=2100,points=fields):
    x,y,r=list(points())[i]
    sql=request(SimpleNamespace(ra=x,dec=y,mjd=61080.),r)
    sql=sql.replace('61000.000000 AND 61160.000000','61340.000000 AND 61390.000000').replace('l.psfflux>620',f'l.psfflux>{floor}')
    d=fetch(sql)
    if len(d)>=129999:raise ValueError('possible truncation')
    if not len(d):return d
    d=d.drop_duplicates('measurement_id')
    d=d[(d.ssobjectid.fillna(0)==0)&(~d.isnegative)&(~d.isdipole)&d.ra.notna()&d.dec.notna()].copy()
    if not len(d):return d
    d['utc']=Time(d.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d

def prepare(d):
    x=select(d)
    return x[abs(x.templateflux.fillna(0))<1.45*x.psfflux].copy().sort_values('utc').reset_index(drop=True)

def gather(start,stop,wide=wide,points=fields,reader=getone):
    wide.mkdir(exist_ok=True,parents=True)
    errors=0
    for k in range(start,min(stop,len(list(points())))):
        if (ROOT/'halt').exists() or (base/'stop').exists() or (wide/'stop').exists():return
        if sum(p.stat().st_size for p in base.glob('*.gz'))>365e6:return
        f=wide/f'{k:03d}.json'
        if f.exists():continue
        try:
            print('request',k,list(points())[k],flush=True)
            d=reader(k)
            nights={}
            if len(d):
                x=prepare(d)
                nights=x.utc.astype(int).value_counts().to_dict()
            row=dict(tile=k,n=len(d),kept=sum(nights.values()),days=len(nights),counts=nights)
            print('result',k,len(d),row['kept'],len(nights),'nights',flush=True)
            f.write_text(json.dumps(row))
            errors=0
        except Exception as e:
            errors+=1
            print('error',k,type(e).__name__,str(e)[:110],flush=True)
            if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(42+60*errors)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=35)
    a=p.parse_args()
    gather(a.start,a.stop)
