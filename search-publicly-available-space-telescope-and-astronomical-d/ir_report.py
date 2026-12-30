"""Color audit and independent verification of the fading of GD 56."""
from irvisits import *
from controls import RESULT,plt,INK,TEAL,ORANGE
from astropy.time import Time


def align():
    # Independent check on the proper-motion sensitivity of the query
    # radius for GD 56. Apply to the target only, keep controls unchanged.
    a=pd.read_csv(O/'neo.csv',dtype={'cc_flags':str,'moon_masked':str})
    d=pd.read_csv(O/'refs.csv')
    q=pd.read_csv(O/'matches.csv')
    a=a.merge(d,left_on='xrow_01',right_on='xrow')
    star=q[q.tic==9266461].iloc[0]
    a=a[a.tic==star.tic].copy()
    dt=Time(a.mjd.to_numpy(),format='mjd').jyear-2016.
    x=3600*(a.ra-star.RA_ICRS)*np.cos(np.deg2rad(star.DE_ICRS))-dt*star.pmRA/1000
    y=3600*(a.dec-star.DE_ICRS)-dt*star.pmDE/1000
    a['offset']=np.hypot(x,y)
    print('GD 56 relative to Gaia (arcsec)',a[a.primary].offset.quantile([.5,.95,1]).round(3).to_dict())
    f=d[d.tic==star.tic]
    target=f[f.primary].iloc[0].source
    for band in ['w1','w2']:
        r=lightcurves(a[~a.primary|(a.offset<.75)],f,band)[target]
        print('restrict to 0.75 arcsec and remeasure',band,stats(r).round(4).to_dict())


def plot(q,s,curves):
    fig,(ab,ax)=plt.subplots(1,2,figsize=(12.6,5.3),dpi=155,gridspec_kw={'width_ratios':[.85,1.25]})
    fig.subplots_adjust(top=.72,bottom=.205,left=.079,right=.972,wspace=.3)
    fig.text(.045,.908,'A white dwarf’s infrared glow faded by a quarter',fontsize=22,color=INK,weight='bold')
    fig.text(.045,.832,'GD 56 has a known debris disk. Both infrared bands faded together while nearby comparison stars changed less.',
             fontsize=11.8,color=INK)
    for axis in (ab,ax):
        axis.spines[['right','top']].set_visible(False)
        axis.grid(axis='y',alpha=.2)
    ab.scatter(q['BP-RP'],q.color,s=14,c='#97adbc')
    ab.axhline(.5,ls='--',lw=1,color=INK)
    r=q[q.color>.5]
    ab.errorbar(r['BP-RP'],r.color,yerr=r.color_err,fmt='o',color=TEAL,ms=5,capsize=2)
    row=q[q.tic==9266461].iloc[0]
    ab.scatter([row['BP-RP']],[row.color],s=55,c=ORANGE,zorder=4)
    ab.annotate('GD 56',xy=(row['BP-RP'],row.color),xytext=(.23,.83),color=ORANGE,
                weight='bold',arrowprops=dict(arrowstyle='-',color=ORANGE))
    ab.text(.47,.54,'Color cut',fontsize=9,color=INK)
    ab.set(xlabel='Optical color, Gaia BP − RP (mag)',ylabel='Infrared color, W1 − W2 (mag)',ylim=(-.6,1.21))
    ab.set_title(f'{len(q)} well-measured matches',color=INK)
    for band,c,k,label in [('w1',TEAL,'o','3.4 μm'),('w2',ORANGE,'s','4.6 μm')]:
        v=curves[9266461,band].dropna()
        base=v.iloc[:4].median()
        flux=100*10**(-.4*(v-base))
        ax.plot(Time(v.index.values,format='mjd').decimalyear,flux,color=c,marker=k,ms=5,
               mfc='white',mew=1.5,label=label,lw=1.4)
    ax.set_title('GD 56 over 21 NEOWISE visits',color=INK)
    ax.set(xlabel='Year',ylabel='Infrared flux relative to early visits (%)',ylim=(68,105))
    ax.legend(frameon=False,loc='upper right',ncol=2)
    fig.text(.044,.045,'Each point on the right is a visit median after field correction. Each band is scaled to its first four visits.',
             fontsize=10.3,color=INK)
    fig.savefig(RESULT/'debris.png')


if __name__=='__main__':
    s,curves=run()
    align()
    q=pd.read_csv(O/'matches.csv')
    keep=['tic','WDJname','GaiaEDR3','designation','dist_x','color','color_err','GW','neighbor_arcsec','neighbor_G','nearby_2mass']
    q[keep].to_csv(RESULT/'colors.csv',index=False,float_format='%.6g')
    s.to_csv(RESULT/'ir_variation.csv',index=False,float_format='%.6g')
    series=pd.concat({f'{tic}_{band}':v for (tic,band),v in curves.items()},axis=1)
    series.to_csv(RESULT/'ir_visits.csv',index_label='mjd',float_format='%.10g')
    plot(q,s,curves)
