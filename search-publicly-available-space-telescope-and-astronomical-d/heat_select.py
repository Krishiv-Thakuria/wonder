"""Find stars with both 12 and 22 micron emission above an empirical photosphere."""
from heat_data import *
from scipy.spatial import cKDTree


def features():
    a=catalog()
    a['bp_rp']=a.BPmag-a.RPmag
    a['mg']=a.Gmag+5*np.log10(a.Plx)-10
    a['jk']=a.Jmag-a.Ksmag
    a['k3']=a.Ksmag-a.W3mag
    a['k4']=a.Ksmag-a.W4mag
    a['pm']=np.hypot(a.pmRA,a.pmDE)
    a['xra']=a.RA_ICRS-5.5*a.pmRA/3.6e6/np.cos(np.deg2rad(a.DE_ICRS))
    a['xdec']=a.DE_ICRS-5.5*a.pmDE/3.6e6
    a['xrow']=a.index
    return a


def screen():
    a=features()
    good=(a.Plx>=10)&(a.Plx/a.e_Plx>25)&(a.RUWE<1.4)&(a.IPDfmp<=2)&(
           a.bp_rp.between(.25,3.6))&(a.Ksmag.between(4.6,13))&(a.e_Ksmag<.055)&(
           a.e_Jmag<.06)&(a.e_W3mag<.09)&(a.W3mag>4.2)&(a.mg>1.5)&(a.mg<13.5)
    z=a[good].copy()
    print('quality',len(z))
    # Compare K minus long-wave colors against stars of similar optical
    # color. W4 errors are also subject to truncation at the survey limit.
    x=z.bp_rp.to_numpy()
    k=cKDTree(x[:,None]).query(x[:,None],k=102)[1]
    k=np.array([row[row!=i][:100] for i,row in enumerate(k)])
    z['delta_color']=np.max(abs(x[k]-x[:,None]),axis=1)
    for f in ['mg','jk','k3','k4']:
        v=z[f].to_numpy()
        ref=np.median(v[k],axis=1)
        scatter=1.4826*np.median(abs(v[k]-ref[:,None]),axis=1)
        z['d'+f]=v-ref
        z['s'+f]=scatter
    for n in [3,4]:
        err=z[f'e_W{n}mag']
        z[f'z{n}']=z[f'dk{n}']/np.sqrt(err**2+z.e_Ksmag**2+z[f'sk{n}']**2+.03**2)
    z['score']=np.minimum(z.z3,z.z4)
    z=z.sort_values('score',ascending=False)
    z.to_csv(OUT/'scores.csv',index=False)
    return z


if __name__=='__main__':
    z=screen()
    print('passes per score',[(k,sum(z.score>=k)) for k in [2,3,4,5,6,8,10]])
    print(z[['xrow','GaiaEDR3','bp_rp','delta_color','dmg','djk','Ksmag','dk3','dk4','W4mag','pm','score']].head(40).round(2).to_string(index=False))
