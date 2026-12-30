"""Test whether the dips track one period. Require predictions across sectors."""
from heat_data import *
from astropy.timeseries import LombScargle
from scipy.stats import spearmanr


def clock():
    b=pd.read_csv(FIG/'half_hours.csv')
    a=pd.read_csv(FIG/'sectors.csv')
    f=np.linspace(.13,6,11741)
    z=[]
    allfits=[]
    for s,g in b.groupby('sector'):
        fit=LombScargle(g.t,g.relative)
        allfits.append(fit.power(f))
    allfits=np.array(allfits)
    # Withhold each sector, choose the highest mean Lomb-Scargle power
    # across the others, and evaluate the withheld sector at that rate.
    for j,(s,g) in enumerate(b.groupby('sector')):
        k=np.delete(allfits,j,axis=0).mean(axis=0).argmax()
        z.append(dict(sector=s,selected_days=1/f[k],unseen_power=allfits[j,k],best_power=allfits[j].max()))
    d=pd.DataFrame(z)
    print('period checks',d.round(4).to_string(index=False))
    d.to_csv(FIG/'cycles.csv',index=False,float_format='%.10g')
    highest=np.argmax(allfits.mean(axis=0))
    print('common highest',1/f[highest],allfits[:,highest])
    print('total',a.n.sum(),len(b))
    return b


def overlap(b):
    z=pd.read_csv(FIG/'optical.csv')
    out=[]
    for r in z.itertuples():
        v=b[abs(b.utc-r.mjd_mid)<.03]
        if not len(v):continue
        out.append(dict(date=r.date[:10],band=r.filtercode,exposure=r.expid,mjd_mid=r.mjd_mid,
                        tess=v.relative.median(),ground=1-r.loss,n=len(v)))
    a=pd.DataFrame(out)
    a.to_csv(FIG/'overlap.csv',index=False,float_format='%.12g')
    # Collapse adjacent pairs in two overlapping ZTF fields to one night.
    y=a.groupby(['date','band']).median(numeric_only=True).reset_index()
    print('same night',len(y))
    for band,d in y.groupby('band'):
        print(band,len(d),spearmanr(d.ground,d.tess).statistic)
    return y


if __name__=='__main__':overlap(clock())
