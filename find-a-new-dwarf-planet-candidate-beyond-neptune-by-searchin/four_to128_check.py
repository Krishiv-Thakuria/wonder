"""Test additional DECam seasons on individual measurements, leave each one out."""
from four_to128_visits import *
from astropy.time import Time
from sky import basis
def known():
    old=pd.read_csv(dest/'TO128-old.csv',dtype={'code':str})
    z=pd.read_csv(dest/'TO128-initial.csv').iloc[0]
    return old,z
def matches():
    p=ROOT/'TO128'
    tables=[pd.read_csv(f) for f in sorted(p.glob('*.matched'))]
    print('queries',len(tables),flush=True)
    return pd.concat([a for a in tables if len(a)],ignore_index=True).sort_values('mid')
def select(v):
    keep=(v.distance<4.5)&(abs(v['diff'])<1.0)&(v['flags']<4)&(v.magerr_auto<.22)&(v.sep<5.)&v.fwhm.between(.35,2.8)&(v.bsemi>.46*v.asemi)
    a=v[keep].sort_values('mid')
    return a
def test(v):
    old,z=known()
    d=select(v)
    print(d[['expnum','mid','filter','mag_auto','sep','distance','diff']].round(4).to_string(index=False))
    a=d[d.mid.between(58141,58146)]
    f=combine(old,a,z,'mid')
    years=np.array([u.year for u in Time(d.mid.values,format='mjd').datetime])
    print('2018 checks',len(a),predict(f,d,'mid')[0].round(4),flush=True)
    for year in sorted(set(years)):
        mask=years==year
        g=combine(old,d[~mask],z,'mid')
        miss,sig=predict(g,d[mask],'mid')
        print('omit',year,len(miss),miss.round(4),sig.round(4),flush=True)
    h=combine(old,d,z,'mid')
    print('joint',len(h.res),np.ptp(np.r_[old.mjd,d.mid]),h.rms,norm(h.res)[len(old):].round(4),elements(h.state))
if __name__=='__main__':test(matches())
