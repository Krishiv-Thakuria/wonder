"""Test short-arc and numbered-object identifications against original positions."""
from decam_angularcheck import *
from canfind_identify import compare,make
from known import Catalog
cases=[('2026 BP17',1,['90069_13621','90069_13853','90069_13947']),('2026 EN138',2,['88019_13396']),('2005 GH228',3,['89559_11703','89559_11031'])]
def live():
    w=work/'1003'
    ex=all_visits()
    m=timed(pd.read_csv(w/'measure.csv.gz'),ex)
    p=w/'known'
    c=Catalog()
    for name,k,ids in cases:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        x=m[m.objectid.isin(ids)].assign(track=k)
        print(name,len(x),flush=True)
        if not len(x):continue
        assert set(x.objectid)==set(ids)
        dest=p/str(k)
        new=not (dest/'arc.csv').exists()
        try:
            f=make(name,k,c,x,p)
            compare(f)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            print(str(e)[:100],flush=True)
        if new:time.sleep(49)
if __name__=='__main__':live()
