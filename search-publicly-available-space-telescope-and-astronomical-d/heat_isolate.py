"""Compare neighbors against propagated positions and collect identifiers."""
from heat_data import *
from xmatch import irsa


def isolate():
    a=pd.read_csv(OUT/'wise.csv',dtype={'GaiaEDR3':str})
    g=pd.read_csv(OUT/'gaia.csv',dtype={'source_id':str})
    t=g.merge(a[['xrow','GaiaEDR3','xra','xdec','Gmag']],left_on='xrow_01',right_on='xrow')
    assert (t.source_id==t.GaiaEDR3).sum()==len(a)
    t=t[t.source_id!=t.GaiaEDR3].copy()
    t['r']=np.hypot(3600*(t.ra-t.xra)*np.cos(np.deg2rad(t.dec))-.0055*t.pmra.fillna(0),
                    3600*(t.dec-t.xdec)-.0055*t.pmdec.fillna(0))
    a['nearby']=a.xrow.map(t.groupby('xrow').r.min())
    a['bright']=a.xrow.map(t[t.phot_g_mean_mag<t.Gmag+5].groupby('xrow').r.min())
    a['single']=a.quiet&~(a.nearby<8)&~(a.bright<14)&(a.delta_color<=.15)
    a['field']=a.single&(a.dmg>-.45)&(a.dmg<1.5)&(abs(a.djk)<.15)
    print(a[['clean','quiet','single','field']].sum(),flush=True)
    cols=['xrow','GaiaEDR3','designation','bp_rp','dmg','djk','Ksmag','dk3','dk4','lat','pm','w4snr','score']
    print(a[a.field][cols].round(2).head(25).to_string(index=False),flush=True)
    a.to_csv(OUT/'isolated.csv',index=False)
    return a


if __name__=='__main__':isolate()
