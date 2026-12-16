"""Independent full-catalog checks for earlier seasons of the matched motions."""
from decam_angularprior import work
from canfind_forecast import *
def test(k,ex,base=work/'1003'/'known'):
    w=base/str(k)
    p=w/'forecast'
    p.mkdir(exist_ok=True)
    if (p/'measure.csv.gz').exists():return
    d=predict_more(w,ex)
    if not len(d):print(k,'no coverage');return
    d=d[d.night.isin(d.night.drop_duplicates().head(20))].groupby('night',sort=False).head(5)
    d.to_csv(p/'plan.csv',index=False)
    print(k,'dates',d.night.nunique(),'visits',len(d),'times',np.round([d.mid.min(),d.mid.max()]),flush=True)
    parts=[]
    for j in range(0,len(d),18):
        f=p/f'objects-{j}.csv.gz'
        if not f.exists():
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            b=nsc(search(d.iloc[j:j+18]),timeout=185)
            if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=8000:raise ValueError(b[:100])
            write(f,b)
            time.sleep(77)
        parts.append(pd.read_csv(f))
    q=assess(d,pd.concat(parts).drop_duplicates('id'))
    if not len(q):print(k,'no matches',flush=True);return
    print(q.nsmallest(8,'sep').round(3).to_string(index=False),flush=True)
    a=q.nsmallest(135,'sep')
    if a.ndet.sum()<2000:measure(a,p)
if __name__=='__main__':
    ex=all_visits()
    for k in [1,2]:
        if (work/'1003'/'known'/str(k)/'new.csv').exists():
            test(k,ex)
            time.sleep(87)
