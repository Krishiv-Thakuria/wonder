"""Test archived catalog positions against the family of trajectories for each pair."""
from decam_angularsurvey import *
from pathlib import Path
import shutil
archive=Path('measurements')/'angular-pair-tests'
def freeze(ids):
    ex=all_visits()
    used=set()
    for i in ids:
        w=work/str(i)
        dst=archive/str(i)
        for f in [w/k for k in ['checks.csv','rates.csv.gz','measure.csv.gz','pairs/measure.csv.gz']]+list((w/'outside').glob('*.csv*')):
            if not f.exists():continue
            p=dst/f.relative_to(w)
            p.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(f,p)
            if f.name in ('measure.csv.gz','plan.csv'):used.update(pd.read_csv(f).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
def audit(w,ex,partial=False):
    p=w/'outside'
    t=select(w).set_index('i')
    z=pd.read_csv(w/'rates.csv.gz')
    keys=set(t['first'])|set(t.second)
    endpoints=z[z.id.isin(keys)]
    a=pd.concat([pd.read_csv(f) for f in sorted(p.glob('fixed-*.csv.gz'))]).drop_duplicates('id')
    stars=a[a.deltamjd>2.]
    ds=AS*cKDTree(vec(stars.ra,stars.dec)).query(vec(endpoints.ra,endpoints.dec))[0]
    fixed=set(endpoints.id[ds<1.3])
    print(w.name,'pairs',len(t),'endpoints',len(endpoints),'fixed within 1.3 arcsec',len(fixed))
    if not (p/'plan.csv').exists():return
    plan=pd.read_csv(p/'plan.csv')
    batches=sorted(p.glob('other-*.csv.gz'))
    js=[int(f.name.split('-')[1].split('.')[0]) for f in batches]
    if not partial:assert sorted(js)==list(range(0,len(plan),19))
    if not js:return
    data=pd.concat([pd.read_csv(f) for f in batches]).drop_duplicates('id')
    data=data[data.deltamjd<.39]
    rows=[]
    for k,q in pd.concat([plan.iloc[j:j+19] for j in js]).groupby('key'):
        r=t.loc[k]
        ids=[r['first'],r.second]
        with redirect_stdout(io.StringIO()):x,s=solution(w,ids,ex)
        assert not set(q.night)&set((x.mjd-.6).astype(int))
        u=q.mid.to_numpy()
        v=predict(s[statecols].to_numpy(),tdb(u)-s.epoch.iloc[0],observer(u,'W84'))[0]
        for j,h in enumerate(q.itertuples()):
            assert max(norm(v[:,j]-vec(h.pra,h.pdec))*AS)<h.radius+3.9
            b=data[abs(data.mjd-h.mjd)<.00006+data.deltamjd*.75].copy()
            b['offset']=AS*cKDTree(v[:,j]).query(vec(b.ra,b.dec))[0]
            b=b[b.offset<h.radius+4.1].sort_values('offset')
            near='' if b.empty else b.id.iloc[0]
            rows.append(dict(field=int(w.name),pair=k,expnum=h.expnum,night=h.night,depth=h.Vlim-x.V.median(),
               fixed=bool(set(ids)&fixed),r=s.iloc[0].r,H=s.iloc[0].H,minH=s.H.min(),maxH=s.H.max(),radius=h.radius,near=near,offset=b.offset.min()))
    out=pd.DataFrame(rows)
    print('tested',len(out),'pairs',out.pair.nunique(),'deep',sum(out.depth>.3),'closest',out.offset.min(),'fixed pairs',out[out.fixed].pair.nunique(),flush=True)
    if out.offset.notna().any():print(out.nsmallest(5,'offset').dropna().round(3).to_string(index=False))
    return out
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    ap.add_argument('--live',action='store_true')
    ap.add_argument('ids',nargs='*',type=int,default=[1011,1012])
    opt=ap.parse_args()
    if opt.freeze:freeze(opt.ids)
    ex=all_visits() if opt.live else pd.read_csv(archive/'visits.csv')
    b=pd.concat([audit((work if opt.live else archive)/str(i),ex,opt.live) for i in opt.ids])
    print('combined',len(b),b[['field','pair']].drop_duplicates().shape[0],'nearest',b.offset.min(),'deeper',sum(b.depth>.3))
