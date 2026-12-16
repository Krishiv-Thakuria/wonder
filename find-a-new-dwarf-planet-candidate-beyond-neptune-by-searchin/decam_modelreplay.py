"""Replay the DR10 coincidence screen and the further tests on three triples."""
from decam_modeltests import *
from decam_colortest import timed
from decam_slowbound import constrained
from canfind_validate import rate
from canfind_profile import statecols
from orbit import Fit
from sky import elements
from pathlib import Path
import shutil,argparse

save=Path('measurements')/'angular-models'

def freeze():
    p=work/'models-52'
    save.mkdir(exist_ok=True,parents=True)
    for f in [p/'anchors.csv',p/'input.csv',*sorted(p.glob('sources-*.csv'))]:
        shutil.copyfile(f,save/f.name)
    used=set()
    for i,js in fields.items():
        w=work/str(i)
        dest=save/str(i)
        dest.mkdir(exist_ok=True)
        a=pd.read_csv(w/'best'/'four.csv')
        ids=' '.join(a[a.trial.isin(js)].ids).split()
        m=pd.read_csv(w/'best'/'measure.csv.gz')
        m=m[m.objectid.isin(ids)]
        m.to_csv(dest/'seeds.csv.gz',index=False)
        used.update(m.exposure)
        for j in js:
            f=w/'best'/f'plan-{j}.csv'
            used.update(pd.read_csv(f).exposure)
            shutil.copyfile(f,dest/f.name)
            f=w/'model-tests'/f'extra-{j}.csv.gz'
            if f.exists():shutil.copyfile(f,dest/f.name)
        for name in ['targets.csv','measure.csv.gz']:
            f=w/'model-check'/name
            if not f.exists():continue
            if name=='measure.csv.gz':used.update(pd.read_csv(f).exposure)
            shutil.copyfile(f,dest/name)
    ex=all_visits()
    ex[ex.exposure.isin(used)].to_csv(save/'visits.csv',index=False)

def matches(p):
    a=pd.read_csv(p/'input.csv')
    b=pd.read_csv(p/'anchors.csv')
    assert len(a)==152 and len(b)==309 and b.id.is_unique
    parts=[]
    for j in range(0,len(b),39):
        q=b.iloc[j:j+39]
        tag=hashlib.sha256(' '.join(q.id).encode()).hexdigest()[:12]
        f=p/f'sources-{j}-{tag}.csv'
        parts.append(proximity(q,pd.read_csv(f)))
    r=pd.concat(parts)
    t=score(a,r)
    h=t[t.coincidence==0].copy()
    assert set(zip(h.field,h.trial))=={(1011,42),(1011,81),(1040,3)}
    return h

def replay(p=save):
    ex=pd.read_csv(p/'visits.csv')
    h=matches(p)
    for z in h.itertuples():
        w=p/str(z.field)
        m=timed(pd.read_csv(w/'seeds.csv.gz'),ex)
        x=m[m.objectid.isin(z.ids.split())]
        assert x.measid.is_unique and x.expnum.is_unique and len(x)==z.n
        f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=z.epoch,limits=(55300.,59200.))
        f.solve(np.array([getattr(z,k) for k in statecols]))
        assert abs(f.rms-z.rms)<1.e-5
        a=pd.read_csv(w/f'plan-{z.trial}.csv')
        assert set(a.night).isdisjoint((x.mjd-.6).astype(int)) and a.night.is_unique
        rd,cov,_=f.predict(a.mid.to_numpy(),'W84')
        change=AS*norm(vec(*rd.T)-vec(a.pra,a.pdec))
        print(z.field,z.trial,'bound fit RMS',f.rms,'r',elements(f.state)['r'],'H',z.H,'independent dates',len(a),'prediction replay discrepancy',max(change))
        assert max(change)<.005
        extra=w/f'extra-{z.trial}.csv.gz'
        if extra.exists():
            q=check(pd.read_csv(extra),a)
            print('single-exposure entries',len(q),'inside 4 x scale',sum(q.scaled<4.),'nearest',q.miss.min(),'best ratio',q.scaled.min())
        if not (w/'measure.csv.gz').exists():continue
        s=pd.read_csv(w/'measure.csv.gz')
        m=timed(s[s.exposure.isin(ex.exposure)],ex)
        if z.field==1040:
            y=m[abs(m.mjd-56834.2)<.2].sort_values('mjd')
            assert set(x[x.mjd<56900].measid)<=set(y.measid) and y.expnum.is_unique
            b=rate(y,ex.set_index('exposure'))
            v=constrained(y,29.,1100.,450,19).iloc[0]
            print('June 2014',len(y),'hours',b['span'],'velocity',b['vx'],b['vy'],'linear RMS',b['rms'],'best bound RMS',v.rms,'chi',v.chi,'max',v['max'])
        else:
            for name,b in x.groupby('objectid'):
                q=m[abs(m.mjd-b.mjd.mean())<.22]
                q=q[~q.measid.isin(b.measid)]
                if not len(q):continue
                gap=AS*norm(vec(q.ra,q.dec)-vec(b.ra.mean(),b.dec.mean()))
                print(name,'other nearby detections',sum(gap<9.),'closest',gap.min())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    replay()
