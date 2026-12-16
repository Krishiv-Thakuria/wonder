"""Check foreground asteroid directions at the times of individual SkyMapper and ZTF visits."""
from sky_fourfit import *
import sky_drifthorizons as horizons
import requests,re

def inspect(d=folder/'tempaudit',limit=8,station='Q55'):
    s=folder/'jpl'
    s.mkdir(exist_ok=True)
    y=measured(d)
    y=y[y.code==station]
    horizons.site=station
    for path in sorted((folder/'skybot').glob('*.txt')):
        if stop() or limit<=0:return
        out=s/(path.stem+'.csv')
        if out.exists():continue
        rows=y[y.id==path.stem]
        if not len(rows):continue
        hits=[v.split('|') for v in path.read_text().splitlines() if v.count('|')>=10 and not v.startswith('#')]
        if not hits:continue
        nearest=min(hits,key=lambda r:float(r[7]))
        if float(nearest[7])>6.:continue
        label=nearest[0].strip() if nearest[0].strip().isdigit() else nearest[1].strip()
        if not re.fullmatch('[1-9][0-9]{0,7}|[12][0-9]{3} [A-Z]{2}[0-9]*',label):continue
        a=horizons.one(rows.assign(object_id=path.stem),label,s)
        a.to_csv(out,index=False)
        limit-=1
        time.sleep(75)
def packets(d=p):
    dirs=[]
    for f in sorted((folder/'jpl').glob('*.csv')):
        a=pd.read_csv(f)
        a['id']=f.stem
        if 'code' not in a:a['code']='I41'
        dirs.append(a[['id','code','mjd','label','jplra','jpldec']])
    pd.concat(dirs).to_csv(d/'horizons.csv',index=False)

def verify(d=p):
    a=pd.read_csv(d/'horizons.csv',dtype={'label':str})
    y=measured(d)
    keys=['id','code','epoch']
    y=y[y.id.isin(a.id)].copy()
    a['epoch']=a.mjd.round(8)
    y['epoch']=y.mjd.round(8)
    z=y.merge(a.drop(columns='mjd'),on=keys,validate='one_to_one')
    assert len(z)==len(a)
    z['miss']=AS*norm(vec(z.jplra,z.jpldec)-vec(z.ra,z.dec))
    print(z.groupby(['id','label']).miss.agg(['size','min','max']).round(4))
    return z
if __name__=='__main__':verify()
