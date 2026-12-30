"""Simultaneous comparison stars, optical checks and infrared visit photometry."""
from heat_control import *
from irvisits import lightcurves
from scipy.stats import spearmanr
from astropy.time import Time


def optical():
    a=pd.read_csv(DIR/'field-z.csv')
    z=pd.read_csv(DIR/'target-z.csv')
    sel=(z.catflags==0)&(z.magerr<.10)
    f=a[(a.catflags==0)&(a.magerr<.1)&(~a.oid.isin(z.oid))].copy()
    groups=[]
    for oid,d in z[sel].groupby('oid'):
        k=f[f.expid.isin(d.expid)]
        v=k.pivot_table(index='expid',columns='oid',values='mag')
        mids=v.median()
        use=(v.count()>=.40*len(d))&(abs(mids-d.mag.median())<2.5)
        v=v.loc[:,use]-mids.loc[use]
        print('references',oid,v.shape[1])
        y=d.copy()
        y['nref']=y.expid.map(v.count(axis=1))
        y['sky_offset']=y.expid.map(v.median(axis=1))
        y['ref_scatter']=y.expid.map(1.4826*v.sub(v.median(axis=1),axis=0).abs().median(axis=1))
        y['ref_dimmest']=y.expid.map(v.max(axis=1))
        y['ref_brightest']=y.expid.map(v.min(axis=1))
        y['corrected']=y.mag-y.sky_offset
        groups.append(y)
    u=pd.concat(groups).sort_values('mjd').query('nref>=4').copy()
    u['mjd_mid']=u.mjd+u.exptime/172800
    u['date']=Time(u.mjd_mid.to_numpy(),format='mjd').isot
    u['baseline']=u.groupby('oid').corrected.transform('median')
    u['delta']=u.corrected-u.baseline
    u['loss']=1.-10**(-.4*u.delta)
    years=Time(u.mjd_mid.to_numpy(),format='mjd').jyear
    u['east']=(u.ra-RA)*3600*np.cos(np.deg2rad(DEC))-.018636*(years-2016.)
    u['north']=(u.dec-DEC)*3600+.009179*(years-2016.)
    use=['oid','field','expid','filtercode','mjd_mid','date','mag','magerr','nref','sky_offset',
         'ref_scatter','ref_dimmest','ref_brightest','corrected','baseline','delta','loss','east','north']
    u[use].to_csv(FIG/'optical.csv',index=False,float_format='%.12g')
    print(len(z),sel.sum(),len(u))
    print(u[u.filtercode=='zi'].nlargest(8,'loss')[use[1:]].round(4).to_string(index=False))
    return u


def colors(d):
    g=d[d.filtercode=='zg']
    r=d[d.filtercode=='zr']
    rows=[]
    for u in g.itertuples():
        q=r.iloc[abs(r.mjd_mid-u.mjd_mid).to_numpy().argmin()]
        dt=1440*(u.mjd_mid-q.mjd_mid)
        if abs(dt)<60:
            rows.append((u.date,u.corrected,q.corrected,u.corrected-q.corrected,dt))
    z=pd.DataFrame(rows,columns=['date','g','r','color','lag'])
    print(z.round(3).to_string(index=False))
    if len(z)>2:print('g,r',spearmanr(z.g,z.r),'color,r',spearmanr(z.color,z.r))
    return z


def local_ir():
    g,a=neighbors()
    g['primary']=g.xrow==0
    g['source']=g.designation
    a=a.merge(g[['xrow','source']],left_on='xrow_01',right_on='xrow')
    rows=[]
    for b in ['w1','w2']:
        t=lightcurves(a,g,b)
        span=t.quantile(.90)-t.quantile(.10)
        print(b,span.iloc[0],span.iloc[1:].median(),span.iloc[1:].max())
        n=t.notna().sum()
        for col in t.columns:
            rows.append(dict(band=b,source=col,span=span[col],visits=n[col]))
        if b=='w1':both=pd.DataFrame({'mjd':t.index,'w1':t.iloc[:,0].values})
        else:both['w2']=t.iloc[:,0].values
    pd.DataFrame(rows).to_csv(FIG/'comparison.csv',index=False,float_format='%.9g')
    both.to_csv(FIG/'local_infrared.csv',index=False,float_format='%.12g')
    print(both.round(3).to_string(index=False))
    print('W1 W2',both[['w1','w2']].corr())
    return both


if __name__=='__main__':
    colors(optical())
    local_ir()
