"""Test the two slow pairs on unused nights and compare with the image widths."""
from decam_angulararc import *
from decam_colorblind import retrieve
from canfind_extra import search
pairs=[['88532_17891','88532_18998'],['89556_10742','89556_12246']]
def prepare(w,ex,live=False):
    p=w/'slow'
    p.mkdir(exist_ok=True)
    targets=[]
    points=[]
    for j,ids in enumerate(pairs):
        y,s=solution(w,ids,ex)
        a=local(y,s,ex)
        y['width']=y.fwhm.to_numpy()/ex.set_index('exposure').loc[y.exposure,'fwhm'].to_numpy()
        print(y[['measid','objectid','mjd','V','fwhm','width']].round(4).to_string(index=False))
        points.append(y)
        q=a[~a.night.isin((y.mjd-.6).astype(int))].copy()
        q['score']=q.Vlim-.4*q.fwhm-.01*q.radius
        targets.append(q.sort_values('score',ascending=False).drop_duplicates('night').head(9).assign(pair=j))
        s.to_csv(p/f'family-{j}.csv',index=False)
    allobs=pd.concat(points,ignore_index=True)
    y=pd.concat(targets,ignore_index=True)
    print('other nights',len(y),flush=True)
    y.to_csv(p/'plan.csv',index=False)
    if not live:return
    m=allobs.drop_duplicates('objectid')
    z=retrieve(m,p/'objects.csv.gz',.0036)
    for r in m.itertuples():
        ds=AS*norm(vec(z.ra,z.dec)-vec(r.ra,r.dec))
        t=z[ds<2.].assign(sep=ds[ds<2.])
        print(r.objectid,t[['id','mjd','deltamjd','ndet','sep']].round(3).to_string(index=False),flush=True)
    if not len(y):return
    f=p/'other.csv.gz'
    if not f.exists():
        time.sleep(82)
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        raw=nsc(search(y),timeout=196)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=8000:raise ValueError(raw[:110])
        write(f,raw)
    d=pd.read_csv(f)
    print('other sources',len(d),flush=True)
    if 0<len(d)<140 and d.ndet.sum()<1800:
        time.sleep(75)
        measure(d,p)
if __name__=='__main__':prepare(work/'1003',all_visits(),True)
