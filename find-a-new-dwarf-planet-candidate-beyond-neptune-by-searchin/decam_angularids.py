"""Reject mutually inconsistent prior identifications on the three-season associations."""
from decam_angularsolve import *
from decam_colorcheck import screen
def inspect(w,ex,c,save=True):
    src=[pd.read_csv(f) for f in (w/'measure.csv.gz',w/'pairs'/'measure.csv.gz') if f.exists()]
    m=pd.concat(src,ignore_index=True).drop_duplicates('measid')
    x=timed(m[m.exposure.isin(ex.exposure)],ex)
    a=screen(x,set(x.objectid),c)
    if save:a.to_csv(w/'known.csv',index=False)
    q=a[a.worst<1.5].set_index('id')
    print(w.name,'groups',len(a),'identified',len(q),q.name.value_counts().to_dict(),flush=True)
    for key in ['checks','orbits']:
        f=w/(key+'.csv')
        if not f.exists():continue
        d=pd.read_csv(f)
        if key=='checks':d['ids']=d['first']+' '+d.second
        d['matched']=d.ids.map(lambda v:sum(k in q.index for k in v.split()))
        d['separate']=d.ids.map(lambda v:len(set(q.name[k] for k in v.split() if k in q.index)))
        if key=='checks':d=d[d.known.notna()]
        print(key,len(d),'matches',d.matched.value_counts().to_dict(),'bodies',d.separate.value_counts().to_dict(),flush=True)
        if len(d[d.matched==0]):print(d[d.matched==0][['ids','n','rms','H','r']].head(6).round(3).to_string(index=False))
        if save:d.to_csv(w/(key+'-tagged.csv'),index=False)
    return a
if __name__=='__main__':
    ex=all_visits()
    c=Catalog()
    for p in sorted(work.glob('1???/measure.csv.gz')):
        inspect(p.parent,ex,c)
