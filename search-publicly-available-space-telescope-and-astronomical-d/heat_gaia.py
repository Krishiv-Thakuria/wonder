"""Resolve the Gaia DR4 identity by position and analyze near-simultaneous colors."""
from heat_control import *
import duckdb
from astropy.time import Time
from scipy.stats import spearmanr
import hashlib
BASE='https://cdn.gea.esac.esa.int/Gaia/gdr4/'
FILES={'xp.parquet':('Astrophysical_parameters/ApXp',1,'e784d7e33c4342050bb086eb6abdc5b6'),
       'em.parquet':('Astrophysical_parameters/ApEmission',1,'c5b54d8af3ecc6e071951c691dfc24a5'),
       'source.parquet':('GaiaSource',1,'41168b74b704f5ad05cd3a170dab787c'),
       'dr4.parquet':('Photometry/EpochPhotometry',7,'d7ffc2a1472bd17a8cb8b1ae2e1fd8ca')}


def data(name):
    path,part,checksum=FILES[name]
    url=BASE+path+'/data/region=000/sector_001/'+path.split('/')[-1]+f'_000_001_{part:03d}.parquet'
    p=fetch(DIR/name,url,interval=1)
    with p.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==checksum
    return duckdb.read_parquet(str(p))


def cross():
    d=data('source.parquet')

    tab=d.filter(f'abs(ra-{RA})<.003 and abs(dec-{DEC})<.003').df()
    print(tab[['source_id','ra','dec','phot_g_mean_mag','parallax','pmra','pmdec']])
    tab.to_csv(OUT/'source.csv',index=False)
    return tab


def valid(g):
    # Exclude truncated, saturated, hot-column and pre-filtered BP/RP samples.
    xp=g.xp_ccd_info_flags.map(lambda x:np.all(np.asarray(x)==0))
    flags=g.phot_ccd_proc_flags.map(lambda x:np.all((np.asarray(x)[-2:]&(1+2+8+32+64+128+256+8192+16384))==0))
    return xp&flags&(g.g_n_obs>=7)&(g.bp_flux_over_error>=8)&(g.rp_flux_over_error>=8)&(
        g.g_flux_over_error>=30)&(g.g_mag.notna())&(g.bp_mag.notna())&(g.rp_mag.notna())


def metrics(g):
    def span(x):return np.quantile(x,.90)-np.quantile(x,.10)
    return dict(visits=len(g),g_span=span(g.g_mag),color_span=span(g.color),
                rho=spearmanr(g.g_mag,g.color).statistic)


def gaia():
    tab=cross()
    assert len(tab)==1
    target=tab.iloc[0]
    sid=int(target.source_id)
    assert sid==int(STAR)
    assert np.hypot((target.ra-RA)*3600*np.cos(np.deg2rad(DEC)),(target.dec-DEC)*3600)<.10
    d=data('dr4.parquet')
    a,b=d.aggregate('min(source_id),max(source_id)').df().iloc[0].to_numpy()
    pool=data('source.parquet').filter(f'source_id BETWEEN {a} AND {b} AND source_id != {sid} AND ruwe<1.4 AND blended=0 AND NOT unreliable_g_photometry AND abs(phot_g_mean_mag-16.63)<1 AND abs(bp_rp-3.02)<.55').project('source_id,phot_g_mean_mag,bp_rp').df()
    pool['dist']=((pool.phot_g_mean_mag-16.63)/.4)**2+((pool.bp_rp-3.02)/.25)**2
    comp=pool.nsmallest(60,'dist')
    ids=','.join(str(i) for i in comp.source_id)
    print('controls',len(comp),flush=True)
    cols='source_id,transit_id,g_obs_time,g_n_obs,g_mag,bp_mag,rp_mag,g_flux,bp_flux,rp_flux,g_flux_over_error,bp_flux_over_error,rp_flux_over_error,xp_ccd_info_flags,phot_ccd_proc_flags'
    e=d.filter(f'source_id IN ({sid},{ids})').project(cols).order('source_id,g_obs_time').df()
    e['accepted']=valid(e)
    e['color']=e.bp_mag-e.rp_mag
    e['color_err']=2.5/np.log(10)*np.hypot(1/e.bp_flux_over_error,1/e.rp_flux_over_error)
    e['bjd_tcb']=e.g_obs_time+2455197.5
    e['flux_ratio']=(e.bp_flux+e.rp_flux)/e.g_flux
    g=e[e.source_id==sid].copy()
    g['relative_ratio']=g.flux_ratio/g.loc[g.accepted,'flux_ratio'].median()
    for limit in [.03,.05,.10,.15]:
        sub=g[g.accepted&(abs(g.relative_ratio-1.)<=limit)]
        print('flux check',limit,metrics(sub))
    pair=g[g.accepted&g.g_mag.between(17.09,17.10)]
    print(pair[['bjd_tcb','g_mag','color','color_err','relative_ratio']].round(5).to_string(index=False))
    print('blue/red flux ratio change',10**(.4*np.ptp(pair.color.values)))

    print('counts',len(g),len(g.dropna(subset=['bp_mag','rp_mag','g_mag'])),sum(g.accepted))
    g=g.drop(columns=['xp_ccd_info_flags','phot_ccd_proc_flags'])
    g.to_csv(FIG/'gaia_epochs.csv',index=False,float_format='%.14g')
    stats=pd.DataFrame([dict(source_id=k,**metrics(w)) for k,w in e[e.accepted].groupby('source_id') if len(w)>=15])
    stats.to_csv(FIG/'gaia_comparison.csv',index=False,float_format='%.10g')
    print(stats[stats.source_id==sid].to_string(index=False))
    print(stats[stats.source_id!=sid].describe().round(3))
    x=g[g.accepted]
    print('median color error',x.color_err.median(),'rho G vs RP',spearmanr(x.g_mag,x.rp_mag))
    print(x.sort_values('g_mag').tail(9)[['g_obs_time','g_mag','color','color_err']].round(4))
    print('quartile',x.groupby(pd.qcut(x.g_mag,4)).color.median())
    # Repeat with one median per observing day to reduce temporal clustering.
    per_day=x.groupby(np.floor(x.g_obs_time))[['color','g_mag']].median()
    print('day count',len(per_day),'rho',spearmanr(per_day.g_mag,per_day.color))
    keep=['source_id','ref_epoch','ra','dec','parallax','parallax_error','pmra','pmdec','ruwe',
          'phot_variable_flag','phot_variable_best_class','phot_g_mean_mag','teff','distance_gspphot']
    tab[keep].to_csv(FIG/'gaia_source.csv',index=False,float_format='%.14g')
    print('ap_emission row count',data('em.parquet').filter('source_id='+STAR).count('*').df().iloc[0].to_numpy()[0])
    xp=data('xp.parquet').filter('source_id='+STAR).df()
    xp[['source_id','teff_espucd','teff_espucd_uncertainty','youthindex_espucd','spectraltype_espels',
         'ew_espels_halpha','ew_espels_halpha_uncertainty','ew_espels_halpha_model',
         'ew_espels_halpha_probability']].to_csv(FIG/'spectrum.csv',index=False,float_format='%.9g')
    return g


if __name__=='__main__':gaia()
