"""Test sensitivity of long-period peaks to the immediate edges of gaps."""
from scipy.ndimage import minimum_filter1d
from sparse import *
from sparse_null import report
from longperiod import best


def clean(path):
    m,t,cad,ok,f,e=read(path)
    full=np.zeros(cad[-1]-cad[0]+1,dtype=bool)
    full[cad-cad[0]]=ok
    # Protect both ends of the 61-sample median trend and the boundaries
    # of the sector on the uncompressed, two-minute cadence grid.
    enough=minimum_filter1d(full.astype('int8'),61,mode='constant',cval=0)>0
    keep=enough[cad-cad[0]]
    # Evaluate the baseline on original samples, then exclude edge scores.
    from periodic import prepare
    x=prepare(t,cad,ok,f,e)
    eligible=np.zeros(len(x),bool)
    ix=(cad-cad[0])//2
    eligible[ix[keep]]=True
    eligible[ix[~keep]]=False
    x[~eligible]=0.
    return x,cad,full,ok,keep


def test():
    a=pd.read_csv(RESULT/'long_peaks.csv')
    a=a[(a.sign==1)&~a['null']].copy()
    rows=[]
    for r in a.itertuples():
        path=lightcurve(filenames(r.sector)[r.tic])
        x,cad,full,ok,keep=clean(path)
        b=best(x)[0]
        rows.append(dict(tic=r.tic,sector=r.sector,original=r.score,p=r.period,
              restricted=b['score'],new_p=b['period'],supp=b['supported'],leave=b['leave_out'],
              kept_fraction=x[:,1].sum()/ok.sum()))
    tab=pd.DataFrame(rows)
    print('selected',len(tab),'remain above cut',sum(tab.restricted>=8),
          'median remaining fraction',tab.kept_fraction.median())
    d=pd.read_csv(RESULT/'sparse_dips.csv')
    for (tic,s),idx in d.groupby(['tic','sector']).groups.items():
        path=lightcurve(filenames(s)[tic])
        _,cad,full,ok,keep=clean(path)
        for j in idx:
            r=d.loc[j]
            distance=min(np.min(abs(c-np.flatnonzero(~full)-cad[0])) for c in (r.cad0,r.cad1))
            start=np.searchsorted(cad,r.cad0)
            end=np.searchsorted(cad,r.cad1)+1
            d.loc[j,'min_bad_cadences']=distance
            d.loc[j,'good_before']=ok[max(0,start-50):start].sum()
            d.loc[j,'good_after']=ok[end:end+50].sum()
        print(tic,'adjacent bad',sum(d.loc[idx,'min_bad_cadences']<=1),'of',len(idx))
    print(tab[tab.tic.isin(d.tic)].round(4).to_string(index=False))
    tab.to_csv(RESULT/'long_edges.csv',index=False,float_format='%.10g')
    d.to_csv(RESULT/'edge_counts.csv',index=False,float_format='%.10g')


if __name__=='__main__':test()
