"""Compare coordinates and independently re-associate bright WISE sources."""
from heat_data import *
from xmatch import irsa
from astropy.coordinates import SkyCoord


def fields():
    a=pd.read_csv(OUT/'scores.csv',dtype={'GaiaEDR3':str})
    q=a[a.score>=3].sort_values('xrow').copy()
    q['lat']=SkyCoord(q.RA_ICRS,q.DE_ICRS,unit='deg').galactic.b.deg
    w=irsa(q,'allwise_p3as_psd','designation,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro,w1snr,w2snr,w3snr,w4snr,ph_qual,cc_flags,ext_flg,nb,w1rchi2,w2rchi2,w3rchi2,w4rchi2,moon_lev,var_flg',16,'heat/allwise')
    z=q.merge(w.sort_values('dist_x').drop_duplicates('xrow_01'),left_on='xrow',right_on='xrow_01',how='left')
    z['consistent']=(abs(z.w3mpro-z.W3mag)<.01)&(abs(z.w4mpro-z.W4mag)<.01)
    z['clean']=(z.dist_x<1)&z.consistent&(z.cc_flags.str[2:]=='00')&(z.ext_flg==0)&(z.nb==1)&(z.w3rchi2<2)&(z.w4rchi2<2)
    z['quiet']=z.clean&(abs(z.lat)>10)
    print('matches, clean, high latitude',len(w),z[['consistent','clean','quiet']].sum(),flush=True)
    z=z.sort_values('score',ascending=False)
    z.to_csv(OUT/'wise.csv',index=False)
    print(z[z.clean][['xrow','GaiaEDR3','bp_rp','dmg','Ksmag','dk3','dk4','dist_x','lat','pm','score']].round(2).head(40).to_string(index=False),flush=True)
    d=q.assign(xra=q.RA_ICRS,xdec=q.DE_ICRS)
    g=irsa(d,'gaia_dr3_source','source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp',22,'heat/gaia')
    g.to_csv(OUT/'gaia.csv',index=False)
    return z


if __name__=='__main__':fields()
