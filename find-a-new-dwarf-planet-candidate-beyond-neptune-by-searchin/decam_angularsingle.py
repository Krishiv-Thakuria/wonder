"""Follow short precise tracks without requiring an apparent second night."""
from decam_angulargraph import *
from canfind_windows import windows,sql
from season_identify import lookup
from pathlib import Path
singles=work/'single'
def select():
    rows=[]
    excluded=set()
    for f in sorted(work.glob('1???/verified.csv')):
        w=f.parent
        d=pd.read_csv(f)
        if (w/'groups.csv').exists():
            excluded.update(' '.join(pd.read_csv(w/'groups.csv').ids).split())
        if (w/'known.csv').exists():
            b=pd.read_csv(w/'known.csv')
            excluded.update(b[b.worst<1.5].id)
        rows.append(d.assign(field=int(w.name)))
    a=pd.concat(rows).drop_duplicates('id')
    b=a[a.width&(a.smooth<3)&(a.sig>3.5)&(a.hmin<5.6)&(~a.id.isin(excluded))].copy()
    b['priority']=.35*b.n+.6*b.sig+.55*b.span-.8*b.hmax-b.spread
    return b.sort_values('priority',ascending=False)
def search(limit=25):
    ex=all_visits()
    a=select()
    singles.mkdir(exist_ok=True)
    a.to_csv(singles/'selected.csv',index=False)
    obs=singles/'skybot'
    obs.mkdir(exist_ok=True)
    failures=0
    for j,t in enumerate(a.itertuples()):
        if j>=limit or (ROOT/'halt').exists() or (work/'stop').exists():return
        if t.id=='131114_2483':continue
        new=not (obs/(t.id+'.txt')).exists()
        try:
            table=lookup(t,obs,'W84')
            lines=[s for s in table.splitlines() if not s.startswith('#') and s.count('|')>=8]
            print(t.field,t.id,'n',t.n,'sig',round(t.sig,2),'Hmax',round(t.hmax,2),'prior',lines[:1],flush=True)
            failures=0
        except (ValueError,requests.RequestException) as err:
            print('exception',str(err)[:115],flush=True)
            failures+=1
            if failures>=2 or getattr(getattr(err,'response',None),'status_code',None) in (401,403,429):return
            time.sleep(92)
            continue
        if new:time.sleep(75)
        if lines:continue
        w=singles/t.id
        w.mkdir(exist_ok=True)
        if (w/'objects.csv.gz').exists():continue
        for _,z in windows(a[a.id==t.id],ex):
            y=z[z.night.isin(z.night.drop_duplicates().head(10))]
            print('window',t.id,len(y),'exposures',y.night.nunique(),'dates',flush=True)
            y.to_csv(w/'plan.csv',index=False)
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            q=sql(t,y).replace('and 25.6 limit',f'and {min(25.55,t.V+1.0):.3f} limit')
            raw=nsc(q,timeout=195)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=30000:raise ValueError(raw[:85])
            write(w/'objects.csv.gz',raw)
            print('entries',raw.count(b'\n')-1,flush=True)
            time.sleep(80)
if __name__=='__main__':search()
