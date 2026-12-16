"""Check unassociated slow pairs against fixed sources and independent nights."""
from decam_angulararc import *
from decam_colorblind import retrieve
from canfind_extra import search
from contextlib import redirect_stdout
import io
def select(w):
    q=pd.read_csv(w/'checks.csv')
    return q[(q.near>20)&(q.hmin<5.4)&(q.days>5)&(q.chi<22)].sort_values('hmax')
def assess(w,ex):
    q=select(w)
    if not len(q):return
    z=w/'outside'
    z.mkdir(exist_ok=True)
    anchors=set(q['first'])|set(q.second)
    x=pd.read_csv(w/'rates.csv.gz')
    d=x[x.id.isin(anchors)]
    print(w.name,'pairs',len(q),'endpoints',len(d),flush=True)
    entries=[]
    for k,r in q.iterrows():
        with redirect_stdout(io.StringIO()):
            y,s=solution(w,[r['first'],r.second],ex)
            s=s.iloc[::max(1,len(s)//250)]
            t=local(y,s,ex)
        t=t[~t.night.isin((y.mjd-.6).astype(int))&(t.radius<120.)].copy()
        if not len(t):continue
        t['key']=r.i
        t['score']=t.Vlim-.4*t.fwhm-.012*t.radius+.3*t.frac
        t=t.sort_values('score',ascending=False).drop_duplicates('night').head(6)
        entries.append(t)
    if entries:
        a=pd.concat(entries,ignore_index=True)
        a['rank']=a.groupby('key').cumcount()
        a=a.sort_values(['rank','score'],ascending=[True,False]).reset_index(drop=True)
        a.to_csv(z/'plan.csv',index=False)
        print('checks',len(a),'pairs with dates',a.key.nunique(),flush=True)
    for j in range(0,len(d),20):
        if (work/'stop').exists() or (ROOT/'halt').exists():return
        p=z/f'fixed-{j}.csv.gz'
        new=not p.exists()
        b=d.iloc[j:j+20]
        u=retrieve(b,p,.003)
        u=u[u.deltamjd>2]
        if len(u):
            sep,ix=cKDTree(vec(u.ra,u.dec)).query(vec(b.ra,b.dec))
            print('known fixed within 1.3 arcsec',sum(sep*AS<1.3),'of',len(b),flush=True)
        if new:time.sleep(90)
    if not entries:return
    for j in range(0,len(a),19):
        if (work/'stop').exists() or (ROOT/'halt').exists():return
        p=z/f'other-{j}.csv.gz'
        if p.exists():continue
        b=nsc(search(a.iloc[j:j+19]),timeout=180)
        if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=8000:raise ValueError(b[:100])
        write(p,b)
        print('entries',j,len(pd.read_csv(p)),flush=True)
        time.sleep(88)
if __name__=='__main__':
    ex=all_visits()
    for i in (1012,1011):assess(work/str(i),ex)
