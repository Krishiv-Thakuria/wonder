"""Replay the two competing identifications for a 2014 track and three 2017 tracks."""
from decam_fragmentcov import *
from decam_longstay import area
from pathlib import Path
import argparse,shutil
save=Path('measurements')/'fast-arcs'
fields=['mjd','ra','dec','raerr','decerr','mag_auto','magerr_auto','fwhm','flags','measid','objectid','exposure','filter']

def freeze():
    ex=all_visits()
    save.mkdir(exist_ok=True,parents=True)
    w=area/'12'/'104460_23347'
    p=store/'13'
    src=[p/'measure.csv.gz',p/'nearby'/'measure.csv.gz']
    raw=pd.concat([pd.read_csv(f) for f in src]).drop_duplicates('measid')
    need=set()
    for k in range(3):
        t=p/f'track-{k}'/'long'
        d=pd.read_csv(t/'motion.csv')
        a=raw[raw.measid.isin(d.measid)]
        assert len(a)==len(d)
        assert not need.intersection(a.measid)
        a[fields].to_csv(save/f'track-{k}.csv.gz',index=False)
        need.update(a.measid)
    used=set(raw[raw.measid.isin(need)].exposure)
    print('2017 IDs',len(need))
    for k,label in cases:
        t=p/f'track-{k}'/'long'
        _,y=series(t,label)
        y[['mjd','ra','dec','code','name','mag']].to_csv(save/f'{label}.csv',index=False)
    shutil.copyfile(p/'track-0'/'long'/'arc.csv',save/'2016-FB59.csv')
    for name,folder in [('2026-FT37',p/'track-1'/'long'/'1'),('2026-DV69',w/'1'),('2026-EJ129',w/'2')]:
        for f in ('arc','state'):shutil.copyfile(folder/(f+'.csv'),save/(name+'-'+f+'.csv'))
    y=pd.read_csv(w.parent/'measure.csv.gz')
    x=y[y.objectid==w.name]
    m=pd.read_csv(w/'broad'/'measure.csv.gz')
    h=pd.read_csv(w/'1'/'forecast'/'measure.csv.gz')
    for name,a in [('seed',x),('other',m),('forecast',h),('third',pd.read_csv(p/'track-2'/'long'/'predictions'/'measure.csv.gz'))]:
        a[fields].to_csv(save/(name+'.csv.gz'),index=False)
        used.update(a.exposure)
    d=pd.read_csv(p/'track-2'/'long'/'predictions'/'plan.csv')
    used.update(d.exposure)
    d[['expnum','pra','pdec','mid','night','sigma','radius']].to_csv(save/'third-plan.csv',index=False)
    ex[ex.exposure.isin(used)].to_csv(save/'visits.csv',index=False)

def archive(name,ex):
    x=timed(pd.read_csv(save/(name+'.csv.gz')),ex)
    assert x.measid.is_unique
    return x.assign(code='W84')

def refit(d,f):
    return Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,d.sig,epoch=f.epoch,limits=(55000.,62000.)).solve(f.state)

def seed(name,x):
    t=pd.read_csv(save/(name+'-state.csv')).iloc[0]
    b=pd.read_csv(save/(name+'-arc.csv'),dtype={'code':str}).assign(sig=.16)
    assert t.body==name.replace('-',' ') and b.mjd.min()>x.mjd.max()
    old=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.sig,epoch=t.epoch,limits=(55000.,62000.)).solve(t[statecols].to_numpy(float))
    err,unc=residual(old,x)
    d=pd.concat([b,x],ignore_index=True)
    h=refit(d,old)
    print(name,'published',len(b),'archival',len(x),'days',round(np.ptp(d.mjd.to_numpy()),2),
          'old fit',old.rms,'prior max',max(err),'major',max(unc),'joint',h.rms,'max',max(norm(h.res)),'dchi',h.chi2-old.chi2,'e',elements(h.state)['e'])
    return old,h,d

def earlier(ex):
    x=archive('seed',ex)
    m=archive('other',ex)
    y=m[m.mjd.between(56746.65,56747.6)]
    assert len(x)==9 and len(y)==17 and y.expnum.is_unique and min(y.mjd)-max(x.mjd)>.75
    a,h,t=seed('2026-DV69',x)
    b,j,u=seed('2026-EJ129',x)
    r=distance(h,y)
    s=distance(j,y)
    good=r[r.sep<.5].copy()
    c=archive('forecast',ex)
    direct=c[c.mjd.between(56746.65,56747.6)]
    assert len(good)==16 and len(direct)==6 and set(direct.measid)<=set(good.measid)
    print('second night',len(y),'selected',len(good),'largest DV69 miss',good.sep.max(),
          'closest alternative',s.loc[good.index].sep.min(),'remaining',r.iloc[-1].sep)
    width=good.fwhm.to_numpy()/ex.set_index('exposure').loc[good.exposure,'fwhm'].to_numpy()
    valid=good[(width>.48)&(width<1.85)]
    for label,q in [('original forecast',direct),('all',good),('width',valid)]:
        print('selection',label,len(q),'unflagged',sum(q['flags']==0))
        for prev,f,d in [(a,h,t),(b,j,u)]:
            z=pd.concat([d,q],ignore_index=True)
            g=refit(z,f)
            print('joint',len(z),'RMS',g.rms,'max',max(norm(g.res)),'dchi',g.chi2-prev.chi2,'e',elements(g.state)['e'])
    other=c[~c.measid.isin(good.measid)]
    g=refit(pd.concat([t,good],ignore_index=True),h)
    print('other forecasts',len(other),'lowest two-axis ratio',distance(g,other).score.min())

def later(ex):
    seen=set()
    for k,label in cases:
        x=archive('track-'+str(k),ex)
        assert x.expnum.is_unique and seen.isdisjoint(x.measid)
        seen.update(x.measid)
        y=pd.read_csv(save/(label+'.csv'),dtype={'code':str}).assign(sig=.27)
        assert len(y)==3 and y.name.str.strip().eq(label).all() and y.mjd.is_unique
        f,z=fit(x,y)
        print(label,'2017',len(x),'nights',(x.mjd-.6).astype(int).nunique(),'median V',x.V.median(),'span',np.ptp(z.mjd.to_numpy()))
        if k==0:
            a=pd.read_csv(save/'2016-FB59.csv',dtype={'code':str})
            g=compare(f,z,a)
            assert g.rms<.30
        else:
            m=archive('third',ex)
            d=pd.read_csv(save/'third-plan.csv')
            assert set(m.expnum)<=set(d.expnum) and set(d.night).isdisjoint((z.mjd-.6).astype(int))
            rd=f.predict(d.mid.to_numpy(),'W84')[0]
            assert max(AS*norm(vec(*rd.T)-vec(d.pra,d.pdec)))<.02
            a=retest(f,z,m)
            print('other visits',len(d),'nights',d.night.nunique(),'entries',len(a),'closest',a.sep.min(),'best ratio',a.score.min())
    x=archive('track-1',ex)
    assert x.expnum.is_unique and seen.isdisjoint(x.measid) and len(seen)+len(x)==118
    old,h,d=seed('2026-FT37',x)
    print('2017 nights',(x.mjd-.6).astype(int).nunique())
    for night in sorted(set((x.mjd-.6).astype(int))):
        test=(x.mjd-.6).astype(int)==night
        g=refit(d[(d.mjd-.6).astype(int)!=night],h)
        err,sig=residual(g,x[test])
        print('omit',night,'max',max(err),'major',max(sig))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    ex=pd.read_csv(save/'visits.csv')
    earlier(ex)
    later(ex)
