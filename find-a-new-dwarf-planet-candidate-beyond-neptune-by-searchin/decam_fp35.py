"""Four-season recovery test for the one-opposition object 2026 FP35."""
from decam_transfer import *
from canfind_chain import make,compare,predict_more,residual,assess
from decam_colorblind import retrieve
from decam_colorid import measure
from orbit import Fit
from pathlib import Path
import shutil,sys
place=work/'1517'/'match-2026-FP35'
packet=Path('measurements/fp35')
fields={1517:'117792_13249 117792_5304 117792_7257',1504:'118306_8311 118306_8453'}
def live():
    ex=all_visits()
    tracks=[]
    for k,ids in fields.items():
        z=points(work/str(k),ex)
        tracks.append(z[z.objectid.isin(ids.split())].assign(track=0))
    old=make('2026 FP35',0,Catalog(),tracks[0],place)
    b=predict_more(old,ex)
    f=old/'forecast'
    f.mkdir(exist_ok=True)
    b=b[b.night.isin(b.night.unique()[:32])]
    b.to_csv(f/'plan.csv',index=False)
    centers=b.groupby('night')[['pra','pdec']].mean().rename(columns={'pra':'ra','pdec':'dec'})
    d=retrieve(centers,f/'objects-0.csv.gz',max(.006,min(.023,b.radius.max()/3600.+.004)))
    p=place/'joint'
    p.mkdir(exist_ok=True)
    for n in ['arc.csv','state.csv']:shutil.copyfile(old/n,p/n)
    y=pd.concat(tracks,ignore_index=True).sort_values('mjd').assign(code='W84')
    y.to_csv(p/'new.csv',index=False)
    a=predict_more(p,ex)
    q=p/'forecast'
    q.mkdir(exist_ok=True)
    a.to_csv(q/'plan.csv',index=False)
    t=assess(a,d)
    if not stop():measure(t[t.sep<2.],q)
def freeze():
    packet.mkdir(exist_ok=True)
    p=place/'joint'
    for n in ['arc.csv','state.csv']:shutil.copyfile(p/n,packet/n)
    ex=all_visits()
    x=pd.read_csv(p/'new.csv')
    z=points(work/'1517',ex)
    b=points(work/'1504',ex)
    assert set(x.measid)==set(z[z.objectid.isin(fields[1517].split())].measid)|set(b[b.objectid.isin(fields[1504].split())].measid)
    k=pd.read_csv(p/'forecast'/'measure.csv.gz')
    x=x[k.columns].copy()
    x['mjd']=x.mjd-pd.read_csv(p/'new.csv').exptime/172800.
    m=pd.concat([x,k],ignore_index=True)
    m.to_csv(packet/'positions.csv.gz',index=False)
    ex[ex.exposure.isin(m.exposure)].to_csv(packet/'visits.csv',index=False)
    d=catalog()
    d[d.id.isin(m.objectid)].to_csv(packet/'motions.csv',index=False)

def verify(path=packet):
    m=pd.read_csv(path/'positions.csv.gz')
    ex=pd.read_csv(path/'visits.csv')
    d=timed(m,ex).assign(code='W84')
    a=pd.read_csv(path/'arc.csv',dtype={'code':str}).assign(sig=.16)
    s=pd.read_csv(path/'state.csv').iloc[0]
    init=s[statecols].to_numpy(float)
    gravity=Fit([55000.,62000.],'W84',[0.,0.],[0.,0.],.2,epoch=s.epoch).g
    def fit(x,seed=init,epoch=s.epoch):
        f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sig,epoch=epoch)
        f.g=gravity
        return f.solve(seed)
    def yr(t):return pd.to_datetime(t.mjd,unit='D',origin='1858-11-17').dt.year
    d['year']=yr(d)
    a['year']=yr(a)
    first=d[d.objectid.isin(fields[1517].split())]
    second=d[d.objectid.isin(fields[1504].split())]
    early=pd.concat([first,second],ignore_index=True)
    later=d[d.objectid=='122411_12818']
    assert [len(z) for z in (first,second,later,a)]==[8,10,71,22]
    f=fit(pd.concat([a,early],ignore_index=True))
    check=d[~d.objectid.isin(early.objectid)].copy()
    check['gap'],check['major']=residual(f,check)
    print(check[check.gap<1.2].groupby('objectid').agg(dict(gap=['size','min','median','max'],V='median')).round(4))
    t=later.mjd.to_numpy()
    v=vec(later.ra,later.dec)
    axis=basis(unit(v.mean(axis=0)))[:2]
    pred=vec(*f.predict(t,'W84')[0].T)
    dt=24.*(t-t.mean())
    rate=[]
    for z in (v,pred):
        delta=AS*(z@axis.T)
        slope,intercept=np.polyfit(dt,delta,1)
        rms=np.sqrt(np.mean(norm(delta-dt[:,None]*slope-intercept)**2))
        fixed=np.sqrt(np.mean(norm(delta-delta.mean(axis=0))**2))
        rate.append(slope)
        print('east/north per hour',slope.round(5),'constant and linear RMS',round(fixed,4),round(rms,4))
    assert norm(rate[0]-rate[1])<.01
    # Separate cross-field test. Use the 2013 seed only and a wider H cut than the main search.
    q=profile(first,nr=490,nv=25)
    z=q[(q.delta<12)&(q.H<9.25)]
    r=z.iloc[np.linspace(0,len(z)-1,min(1900,len(z)),dtype=int)]
    cat=pd.read_csv(path/'motions.csv').sort_values('mjd').reset_index(drop=True)
    pool=Footprint(cat)
    h=pool.update(first,r,pool.candidates(first,r))
    g=h[h.id=='122411_12818'].iloc[0]
    print('transfer residual',g.rms,'rate mismatch',g.mismatch,'H',g.H)
    assert g.mismatch<.2
    x=pd.concat([early,later],ignore_index=True)
    assert x.expnum.is_unique and x.measid.is_unique
    prior=fit(x,g[statecols].to_numpy(float),g.epoch)
    miss,formal=residual(prior,a)
    print('earlier seasons only to Rubin',miss.min(),miss.max(),formal.max())
    assert max(miss)<2.5
    all_data=pd.concat([x,a],ignore_index=True)
    joint=fit(all_data)
    print('all',len(all_data),'rms',joint.rms,'largest',norm(joint.res).max())
    print({k:round(float(v),6) for k,v in elements(joint.state).items()})
    assert joint.rms<.14
    for year,y in all_data.groupby('year'):
        omit=fit(all_data[all_data.year!=year],joint.state)
        err,sig=residual(omit,y)
        print('omit',year,len(y),np.round([np.sqrt(np.mean(err**2)),max(err),max(sig)],4))
        assert err.max()<{2013:.18,2014:.24,2019:.34,2026:2.5}[year]
    return joint,all_data
if __name__=='__main__':
    if '--live' in sys.argv:live()
    if '--freeze' in sys.argv:freeze()
    verify()
