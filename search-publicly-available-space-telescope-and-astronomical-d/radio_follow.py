"""Find the nearest detection in every beam to the November 5 candidate."""
from radio_search import FIG, LIGHT, load_hits, score, np, pd


def follow():
    t=pd.read_csv(FIG/'scans.csv')
    s=t[t.month=='2025_11'].set_index('scan',drop=False)
    result=[]
    for j,b,_ in load_hits('undated'):
        r=s.loc[j]
        if j==1:
            a=score(b,r)
            chosen=a[a.match&a.isolated]
            assert len(chosen)==1
            rest=chosen.rest_hz.item()
        # Use each worker's own start time for the predicted frequency.
        local_v=r.rv_ms+r.accel*(b.mjd-r.mjd)*86400
        delta=b.hz-rest*(1-local_v/LIGHT)
        k=abs(delta).groupby(b.beam).idxmin()
        closest=b.loc[k].copy()
        closest['offset_hz']=delta.loc[k]
        closest['offset_channels']=closest.offset_hz/(r.df*1e6)
        closest['scan']=j
        result.append(closest)
        print('scan',j,'minimum distance',abs(closest.offset_hz).min())
        print(closest.groupby(closest.offset_channels.round(2)).snr.agg(['size','min','max']).head(15))
        print('target S/N rank',closest.snr.rank(ascending=False)[closest.beam==0].item())
    d=pd.concat(result,ignore_index=True)
    d.to_csv(FIG/'nov5_followup.csv',index=False,float_format='%.15g')
    return d


if __name__=='__main__':follow()
