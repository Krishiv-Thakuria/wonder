"""Rebuild two-sided DECam arcs and count independent positions around fixed anchors."""
from decam_colorfourth import *
from pathlib import Path
import shutil
archive=Path('measurements')/'local-arcs'
def freeze():
    archive.mkdir(exist_ok=True)
    a=pd.read_csv(work/'strong.csv').head(12)
    a.to_csv(archive/'anchors.csv',index=False)
    exp=set()
    for key in a.id:
        name=key+'-17'
        p=archive/key
        p.mkdir(exist_ok=True)
        w=work/'arc'/name
        shutil.copyfile(w.with_suffix('.csv.gz'),p/'cone.csv.gz')
        if (w/'measure.csv.gz').exists():
            src=w/('all.csv.gz' if key=='107314_34106' else 'measure.csv.gz')
            shutil.copyfile(src,p/'measure.csv.gz')
            exp.update(pd.read_csv(src).exposure)
        prior=work/'prior'/(key+'.csv')
        if prior.exists():
            d=pd.read_csv(prior)
            d[['measid','body','ra','dec','jplra','jpldec']].to_csv(p/'prior.csv',index=False)
    ex=all_visits()
    ex[ex.exposure.isin(exp)].to_csv(archive/'visits.csv',index=False)
def replay():
    a=pd.read_csv(archive/'anchors.csv').set_index('id',drop=False)
    ex=pd.read_csv(archive/'visits.csv')
    counts=[]
    allfour=[]
    fits=[]
    for key,r in a.iterrows():
        p=archive/key
        body=''
        if (p/'prior.csv').exists():
            d=pd.read_csv(p/'prior.csv')
            err=AS*norm(vec(d.ra,d.dec)-vec(d.jplra,d.jpldec))
            if max(err)<1.5:body=d.body.iat[0]
            print('JPL check',key,body,len(d),'max',max(err),flush=True)
        y=pd.read_csv(p/'cone.csv.gz')
        q=search_arc(y,r)
        n=0 if q is None else len(q)
        count=dict(id=key,entries=len(y),proposed=n,measurements=0,fits=0,identified=int(bool(body)))
        counts.append(count)
        if not n:continue
        raw=pd.read_csv(p/'measure.csv.gz')
        assert set(raw.objectid)==set(q['first'])|set(q['second'])|set(q.third)
        m=timed(raw,ex)
        count['measurements']=len(m)
        assert m.measid.is_unique
        if body:assert set(d.measid)==set(m[m.objectid==key].measid)
        u=fit(q,r,m)
        count['fits']=len(u)
        if not len(u):continue
        fits.append(u.assign(body=body))
        extra=predict_more(p,u,y,r)
        allfour.append(extra.assign(anchor=key))
    b=pd.DataFrame(counts)
    print(b.to_string(index=False))
    print('sums',b.drop(columns='id').sum().to_dict())
    u=pd.concat(fits,ignore_index=True)
    z=pd.concat(allfour,ignore_index=True)
    h=z[(z.dV<1.25)&(z.gap>.5)]
    print('fourth',h.groupby('control').size().reindex(range(9),fill_value=0).to_list())
    print('fits tied to JPL',sum(u.body!=''),'H<6',sum(u.H<6),'brightest by anchor')
    print(u.assign(anchor=u.ids.str.split().str[0]).sort_values('H').drop_duplicates('anchor')[['body','ids','n','H','r','q','p']].round(4).to_string(index=False))
    print('fourth hits',h[h.control==0].head(12).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
