"""Differential NEOWISE photometry, using identical cuts on targets and controls."""
import numpy as np
import pandas as pd
from common import O
from controls import RESULT,plt,INK,TEAL,ORANGE


def lightcurves(a,d,band):
    # One common visit index per field. Filter each band independently
    # and do not turn upper limits into detections.
    a=a.sort_values('mjd').copy()
    a['visit']=(a.mjd.diff()>10).cumsum()
    times=a.groupby('visit').mjd.median()
    n=int(band[-1])-1
    quality=(a.qual_frame>0)&(a.qi_fact>0)&(a.saa_sep>0)&(a.moon_masked.str[n]=='0')&(
        a.cc_flags.str[n]=='0')&a.ph_qual.str[n].isin(['A','B','C'])&a[band+'sigmpro'].notna()
    groups=a[quality].groupby(['visit','source'])[band+'mpro']
    m=groups.median().unstack().where(groups.count().unstack()>=5)
    m=m.reindex(columns=d.source)
    z=m-m.median()
    # Leave out each object in turn. Other comparisons never include
    # the science target, which could itself be variable.
    ensemble=z.loc[:,d[~d.primary].source]
    corrected={}
    for name in z.columns:
        comp=ensemble.drop(columns=[name],errors='ignore')
        ref=comp.median(axis=1).where(comp.count(axis=1)>=10)
        corrected[name]=z[name]-ref
    b=pd.DataFrame(corrected)
    b=b-b.median()
    b.index=times.loc[b.index].values
    return b


def stats(y):
    x=y.dropna().sort_index()
    if len(x)<10:
        return pd.Series({'n':len(x),'span':np.nan,'change':np.nan,'max':np.nan})
    return pd.Series(dict(n=len(x),span=x.quantile(.90)-x.quantile(.10),
                 change=x.iloc[-4:].median()-x.iloc[:4].median(),max=x.max()-x.min()))


def run():
    d=pd.read_csv(O/'refs.csv')
    a=pd.read_csv(O/'neo.csv',dtype={'cc_flags':str,'moon_masked':str}).merge(d,left_on='xrow_01',right_on='xrow')
    out=[]
    curves={}
    for tic,f in d.groupby('tic'):
        name=f[f.primary].iloc[0].source
        for band in ['w1','w2']:
            y=lightcurves(a[a.tic==tic],f,band)
            tab=y.apply(stats).T
            obj=tab.loc[name]
            comp=tab.drop(name).dropna()
            ngt=(comp.span>=obj.span).sum() if np.isfinite(obj.span) else np.nan
            out.append(dict(tic=tic,band=band,**obj.to_dict(),nctrl=len(comp),
                    ctrl_med=comp.span.median(),ctrl_max=comp.span.max(),higher=ngt))
            curves[tic,band]=y[name]
    summary=pd.DataFrame(out)
    print(summary.round(4).to_string(index=False))
    return summary,curves


if __name__=='__main__':
    summary,curves=run()
    for item,series in curves.items():
        print(item,series.round(2).values)
