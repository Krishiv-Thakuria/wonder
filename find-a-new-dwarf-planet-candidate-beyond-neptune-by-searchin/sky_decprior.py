"""Identify the constituent nights of the closest southern forecast."""
from sky_decverify import *
import sky_drifthorizons as jpl
from season_identify import lookup
from types import SimpleNamespace

def sample(p=packet):
    a=pd.read_csv(p/'seeds.csv').set_index('trial').loc[74087]
    d=pd.read_csv(p/'original.csv',dtype={'code':str,'source':str})
    v=d[d.uid.isin(list(map(int,a.ids.split())))].copy()
    h=pd.read_csv(p/'visits.csv')
    i=h[(h.trial==74087)&(h.control==0)].object_id.item()
    b=measure(pd.read_csv(p/'frames.csv'))
    b=b[b.object_id==i].assign(name='SM'+str(i),code='Q55')
    cols=['name','code','ra','dec','mjd','V']
    return pd.concat([v[cols],b[cols]],ignore_index=True)

def retrieve():
    x=sample()
    path=dest/'lookup'
    path.mkdir(exist_ok=True)
    bad=0
    for label,y in x.groupby('name'):
        if stop():return
        r=y.iloc[0]
        save=path/(label+'.csv')
        if save.exists():continue
        if r.code=='W84':
            key=label.split('+')[0]
            folder=out/'prior'
        else:key,folder=label,path
        assert key.replace('_','').isalnum()
        info=SimpleNamespace(id=key,mjd=round(r.mjd,5),ra=round(r.ra,4),dec=round(r.dec,4))
        try:
            txt=lookup(info,folder,r.code)
            rows=[v.split('|') for v in txt.splitlines() if v.count('|')>=10 and not v.startswith('#')]
            if rows:
                best=min(rows,key=lambda z:float(z[7]))
                des=best[0].strip() if best[0].strip().isdigit() else best[1].strip()
                print(label,des,best[4],best[7],flush=True)
                if float(best[7])<6. and not stop():
                    jpl.site=r.code
                    s=jpl.one(y.assign(object_id=label),des,path)
                    s.to_csv(save,index=False)
                    bad=0
            else:print(label,'no table',flush=True)
        except (ValueError,requests.RequestException,AssertionError) as e:
            print(type(e).__name__,str(e)[:130],flush=True)
            bad+=1
            if bad>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(102+bad*80)

if __name__=='__main__':retrieve()
