"""Search for changes at 3.4 and 4.6 microns in the screened stars."""
from heat_data import *
from xmatch import irsa
NCOLS='ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,ph_qual,cc_flags,saa_sep,moon_masked'


def epochs():
    q=pd.read_csv(OUT/'experiments.csv').sort_values('xrow')
    e=irsa(q,'neowiser_p1bs_psd',NCOLS,7,'heat/epochs')
    a=pd.read_csv(OUT/'scores.csv')
    e=e.merge(a[['xrow','pmRA','pmDE','xra','xdec']],left_on='xrow_01',right_on='xrow')
    dt=(e.mjd-55379.625)/365.25
    e['dx']=(e.ra-e.xra)*3600*np.cos(np.deg2rad(e.xdec))-e.pmRA*dt/1000
    e['dy']=(e.dec-e.xdec)*3600-e.pmDE*dt/1000
    e['sep']=np.hypot(e.dx,e.dy)
    e=e[(e.sep<1.5)&(e.qual_frame>0)&(e.qi_fact>0)&(e.saa_sep>0)&
        (e.moon_masked.str[:2]=='00')&(e.cc_flags.str[:2]=='00')&
        (e.ph_qual.str.match('^[AB][AB]'))&e.w1sigmpro.notna()&e.w2sigmpro.notna()].copy()
    e=e.sort_values(['xrow','mjd'])
    e['visit']=((e.xrow.diff()!=0)|(e.mjd.diff()>10)).cumsum()
    t=e.groupby(['xrow','visit']).agg(mjd=('mjd','median'),w1=('w1mpro','median'),
               w2=('w2mpro','median'),n=('mjd','size'),dx=('dx','median'),dy=('dy','median'))
    t=t[t.n>=5].reset_index()
    t['color']=t.w1-t.w2
    stats=t.groupby('xrow')[['w1','w2','color']].agg(lambda s:s.quantile(.9)-s.quantile(.1))
    stats['visits']=t.groupby('xrow').size()
    print(stats.sort_values('w2',ascending=False).round(3).head(16))
    print(t[t.xrow==3778].round(3).to_string(index=False))
    t.to_csv(OUT/'epochs.csv',index=False)
    return t


if __name__=='__main__':epochs()
