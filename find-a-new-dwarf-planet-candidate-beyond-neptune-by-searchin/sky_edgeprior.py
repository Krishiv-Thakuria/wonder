"""Query a small control sample at I41 and check known identifications at every epoch."""
from sky_jointedges import *
import sky_drifthorizons as horizons
from season_identify import lookup
import requests,re
from types import SimpleNamespace

def short():
    a=pd.read_csv(folder/'verified.csv')
    return a[(a.e<1)&(a.q>10)&(a.rms<.34)&(a.maxerr<.73)].sort_values('rms')

def names():
    k=short().ids.str.split().explode()
    # Prioritize paths predicting an additional southern visit.
    priority=['ZTF20ablkjfb','ZTF22abqqdkc','ZTF22aapyllk','ZTF25abbbcmz']
    return list(dict.fromkeys(priority+list(k[k.str.startswith('ZTF')].value_counts().index)))

def identify(limit=35):
    p=folder/'skybot'
    p.mkdir(exist_ok=True)
    z=pd.read_csv(folder/'associations.csv.gz')
    for oid in names():
        if stop() or limit<=0:return
        if (p/(oid+'.txt')).exists():continue
        r=z[z.oid==oid].iloc[0]
        q=SimpleNamespace(id=oid,mjd=round(r.mjd,4),ra=round(r.ra,3),dec=round(r.dec,3))
        try:
            v=lookup(q,p,'I41')
            y=[a for a in v.splitlines() if a.count('|')>=9 and not a.startswith('#')]
            print(oid,len(y),y[0][:125] if y else '',flush=True)
        except (ValueError,requests.RequestException) as e:
            print(type(e).__name__,flush=True)
            return
        limit-=1
        time.sleep(91)

def follow(minutes=65,limit=45):
    horizons.site='I41'
    s=folder/'jpl'
    s.mkdir(exist_ok=True)
    x=pd.read_csv(folder/'associations.csv.gz')
    until=time.monotonic()+60*minutes
    fail=0
    while time.monotonic()<until and not stop():
        for f in sorted((folder/'skybot').glob('ZTF*.txt')):
            if stop() or time.monotonic()>=until or limit<=0:return
            p=s/(f.stem+'.csv')
            y=x[x.oid==f.stem].assign(object_id=f.stem)
            if p.exists() and set(pd.read_csv(p).candid)==set(y.candid):continue
            if not len(y):continue
            hits=[v.split('|') for v in f.read_text().splitlines() if v.count('|')>=10 and not v.startswith('#')]
            if not hits:continue
            z=min(hits,key=lambda r:float(r[7]))
            if float(z[7])>6.:continue
            label=z[0].strip() if z[0].strip().isdigit() else z[1].strip()
            if not re.fullmatch('[1-9][0-9]{0,7}|[12][0-9]{3} [A-Z]{2}[0-9]*',label):continue
            try:
                a=horizons.one(y,label,s)
                a.to_csv(p,index=False)
                fail=0
            except (ValueError,requests.RequestException,AssertionError) as e:
                print(type(e).__name__,str(e)[:120],flush=True)
                fail+=1
                if fail>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            limit-=1
            time.sleep(84+fail*80)
        time.sleep(55)

def report():
    x=pd.concat([pd.read_csv(p) for p in (folder/'jpl').glob('ZTF*.csv')])
    matched=x.groupby('oid').miss.max()
    good=set(matched[matched<1.].index)
    d=short()
    keep=d[~d.ids.apply(lambda ids:bool(good.intersection(ids.split())))]
    print(len(x),'detections',len(good),'matched groups',len(d)-len(keep),'of',len(d),'links explained')
    print(keep[['tile','row','rms','q','H','ids']].head(12).round(3).to_string(index=False))
    return keep

if __name__=='__main__':report()

def controls():
    from sky_moon import horizons as moon
    w=folder/'42'
    h=pd.read_csv(w/'hits.csv')
    v=h[(h.control==0)&(h.code=='I41')].drop_duplicates('id')
    d=pd.read_csv(folder/'associations.csv.gz')
    x=d[d.oid.isin(v.id)].sort_values(['mjd','oid']).drop_duplicates('candid').copy()
    if not (w/'moon.csv').exists() and not stop():
        x[['jplra','jpldec']]=moon(x,station='I41')
        x.to_csv(w/'moon.csv',index=False)
        time.sleep(85)
    ids=['ZTF25abfiruc','ZTF25abfretz','ZTF25abgccnn']
    y=d[d.oid.isin(ids)].sort_values('mjd').drop_duplicates('candid').copy()
    if not (folder/'cybele.csv').exists() and not stop():
        horizons.site='I41'
        z=horizons.one(y.assign(object_id=y.oid),'16882',folder)
        z.to_csv(folder/'cybele.csv',index=False)
