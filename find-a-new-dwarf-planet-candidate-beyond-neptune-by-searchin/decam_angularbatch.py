"""Measure the highest significance groups and viable three-season links."""
from decam_angularcheck import *
from decam_colorid import measure
def choice(w,a):
    b=normal(a)
    ids=[]
    if (w/'seeds.csv.gz').exists():
        z=pd.read_csv(w/'seeds.csv.gz')
        z=z.sort_values(['weak','dV'],ascending=[False,True])
        ids=list(dict.fromkeys((' '.join(z.ids)).split()))
    high=b[(b.sig>3.2)&(b.ndet>=3)].sort_values('sig',ascending=False)
    if len(ids)>110:ids=ids[:110]
    return pd.concat([a[a.id.isin(ids)],high]).drop_duplicates('id').head(154)
def batch(minutes):
    ex=all_visits()
    stop=time.monotonic()+60*minutes
    while True:
        for p in sorted(work.glob('1???/raw.csv.gz')):
            if (ROOT/'halt').exists() or (work/'stop').exists() or time.monotonic()>stop:return
            w=p.parent
            i=int(w.name)
            if (w/'complete').exists():continue
            a=getrates(i)
            if a is None:continue
            print(i,flush=True)
            if i>=1003:
                report(a)
                if len(a)<6000 and not (w/'seeds.csv.gz').exists():triples(a,w)
            if (w/'measure.csv.gz').exists():
                assess(w,ex)
                (w/'complete').touch()
                continue
            d=choice(w,a)
            if not len(d):
                (w/'complete').touch()
                continue
            d.to_csv(w/'targets.csv',index=False)
            print('request',i,len(d),d.ndet.sum(),flush=True)
            if measure(d,w) is None:return
            assess(w,ex)
            (w/'complete').touch()
            time.sleep(99)
        if time.monotonic()>stop:return
        time.sleep(54)
if __name__=='__main__':batch(98)
