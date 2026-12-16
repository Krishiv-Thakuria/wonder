"""Resolve competing associations for a 2019 April track in a DEEP sequence."""
from decam_angulararc import *
from decam_angulargraph import points
from survey_api import nsc,write
from sky import unit,lonlat,vec,norm,AS,observer,tdb
from canfind_profile import statecols
import requests,time
field=work/'1509'
groups={1:"119346_2161 119345_10376 119345_10379 119345_10382",3:"119346_2161 119857_12703"}
def setup(ex):
    z=points(field,ex)
    for k,s in groups.items():
        w=field/('joint'+str(k))
        w.mkdir(exist_ok=True)
        y=z[z.objectid.isin(s.split())].sort_values('mjd')
        assert y.expnum.is_unique
        f=profile(y,nr=1120,nv=29)
        a=f[f.delta<9]
        y.to_csv(w/'motion.csv',index=False)
        b=a.iloc[np.linspace(0,len(a)-1,min(610,len(a)),dtype=int)]
        b.to_csv(w/'family.csv',index=False)
        d=local(y,b,ex,days=122)
        d.to_csv(w/'visits.csv',index=False)
        dates(b,ex).to_csv(w/'other.csv',index=False)
def objects():
    from decam_colorblind import retrieve
    for tag,nights in [('new',[58575,58576,58608,58610]),('same',[58574,58607]),('may',[58636,58637]),('feb',[58540])]:
        for k in groups:
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            w=field/f'joint{k}'
            d=pd.read_csv(w/'visits.csv')
            d=d[d.night.isin(nights)]
            if not len(d):continue
            f=w/f'{tag}-catalog.csv.gz'
            fresh=not f.exists()
            v=vec(d.pra,d.pdec)
            rows=[];width=[]
            for night,x in d.groupby('night'):
                u=vec(x.pra,x.pdec)
                cen=unit(u.mean(axis=0))
                a,b=lonlat(cen)
                width.append((AS*norm(u-cen)+x.radius).max()+5.)
                rows.append(dict(ra=a,dec=b))
            z=retrieve(pd.DataFrame(rows),f,max(width)/3600.)
            z=z[(z.mjd-.6).astype(int).isin(nights)&(z.deltamjd<.4)].copy()
            print(k,tag,'entries',len(z),flush=True)
            if len(z):
                s=pd.read_csv(w/'family.csv')
                t=z.mjd.to_numpy()+.0006
                u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
                gap=AS*norm(u-vec(z.ra,z.dec))
                z['miss']=gap.min(axis=0)
                z['model']=gap.argmin(axis=0)
                z['H']=s.H.to_numpy()[z.model]
                z=z.sort_values('miss')
                z.to_csv(w/f'{tag}-close.csv',index=False)
                print(z[z.miss<1.5][['id','mjd','ndet','gmag','rmag','imag','miss','H']].round(4).head(12).to_string(index=False),flush=True)
            if fresh:time.sleep(90)

def recover():
    from decam_colorid import measure
    ex=all_visits()
    setup(ex)
    objects()
    for k in groups:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        w=field/f'joint{k}'
        x=pd.read_csv(w/'motion.csv')
        if k==1:
            d=pd.read_csv(w/'new-close.csv')
            z=timed(measure(d[d.miss<1.],w),ex)
            x=pd.concat([x,z],ignore_index=True).sort_values('mjd')
            x.to_csv(w/'forty.csv',index=False)
        q=pd.read_csv(w/'same-close.csv')
        b=q[(q.miss<1.25)&~q.id.isin(x.objectid)]
        p=w/'full'
        p.mkdir(exist_ok=True)
        m=timed(measure(b,p),ex)
        d=pd.concat([x,m],ignore_index=True).sort_values('mjd')
        assert d.expnum.is_unique
        d.to_csv(p/'screen.csv',index=False)
        if k==1:
            a=profile(d,nr=2290,nv=49)
            a=a[a.delta<9.]
            a.to_csv(p/'family.csv',index=False)
            s=a.iloc[np.linspace(0,len(a)-1,min(680,len(a)),dtype=int)]
            dates(s,ex).to_csv(p/'other.csv',index=False)
            time.sleep(60)
if __name__=='__main__':recover()
