"""Conditional recovery and geometry-weighted sensitivity by Gaia source."""
from disks import systems,collect,RADII,RUN
from controls import plt,RESULT,INK,TEAL,ORANGE
import numpy as np
import pandas as pd


def aggregate():
    d=systems()
    if not all((RUN/(p+'.json')).exists() for p in d['product']):
        raise RuntimeError('Finish disks.py first')
    t=collect(d)
    n=len(RADII)
    assert len(t)%n==0
    skipped=d[~d['product'].isin([(p.name[:-5]) for p in RUN.glob('*.json') if p.stat().st_size>2])]
    print('skipped',list(zip(skipped.tic,skipped.sector)))
    assert not t.duplicated(['tic','sector','radius']).any()
    assert t.groupby('gaia').p.nunique().max()==1
    g=t.groupby(['gaia','radius']).agg(sectors=('sector','size'),p=('p','first'),
          fraction=('crowd','max'),Tmag=('Tmag','min'),chord=('chord','first'),
          p_transit=('p_transit','first'),minutes=('minutes','first'),peak=('max_loss','max'),
          recovered=('recovered','max')).reset_index()
    assert g.groupby('gaia').size().eq(n).all()
    g['weighted']=g.recovered*g.p_transit
    g['period_group']=pd.cut(g.p,[.19,.5,1,2.31],labels=['0.2–0.5','0.5–1','1–2.3'])
    g['aperture']=np.where(g.fraction>=.5,'at least half','less than half')
    g['visits']=np.where(g.sectors==1,'one','multiple')
    g['impact']=np.where(g.chord<.5,'inner half','outer half')
    rows=[]
    for feature in ('period_group','aperture','visits','impact'):
        for (label,r),part in g.groupby([feature,'radius'],observed=True):
            rows.append(dict(group=feature,level=label,radius=r,N=len(part),
                        recovered=part.recovered.sum(),rate=part.recovered.mean(),
                        weighted=part.weighted.mean(),minutes=part.minutes.median()))
    strata=pd.DataFrame(rows)
    strata.to_csv(RESULT/'disk_groups.csv',index=False,float_format='%.8g')
    table=g.groupby('radius').agg(N=('gaia','size'),recovered=('recovered','sum'),
           rate=('recovered','mean'),geom=('p_transit','mean'),weighted=('weighted','mean'),
           minutes=('minutes','median'),median_peak=('peak','median'))
    # Resample stars as a unit. Keep their visits, radii and common geometry
    # together. These are intervals for this empirical experiment only.
    a=g.pivot(index='gaia',columns='radius',values='recovered').to_numpy(float)
    b=g.pivot(index='gaia',columns='radius',values='weighted').to_numpy()
    rng=np.random.default_rng(2325)
    res=[]
    for i in range(100):
        pick=rng.integers(len(a),size=(100,len(a)))
        res.append(np.column_stack([v[pick].mean(axis=1) for v in (a,b)]))
    lo,hi=np.quantile(np.vstack(res),[.025,.975],axis=0)
    table['lo'],table['hi']=lo[:n],hi[:n]
    table['weighted_lo'],table['weighted_hi']=lo[n:],hi[n:]
    table.to_csv(RESULT/'disk_response.csv',float_format='%.10g')
    print(table.round(6).to_string())
    print(strata[strata.radius==1].round(4).to_string(index=False))
    return table,strata


def figure(a,b):
    fig,(ax,h)=plt.subplots(1,2,figsize=(12.4,5.7),dpi=145)
    fig.subplots_adjust(top=.712,left=.08,bottom=.222,right=.965,wspace=.255)
    fig.text(.05,.907,'Which small objects could this search see?',fontsize=22,color=INK,weight='bold')
    fig.text(.05,.83,'Synthetic circular shadows in real observations. Every simulated orbit here passes in front of the star.',fontsize=12,color=INK)
    for axis in (ax,h):
        axis.spines[['top','right']].set_visible(False)
        axis.set(xlabel='Object radius (Earth radii)',ylim=(-2,102),xticks=RADII)
        axis.grid(axis='y',alpha=.2)
    r=a.index.to_numpy()
    ax.plot(r,100*a.rate,'o-',color=TEAL,lw=2)
    ax.fill_between(r,100*a.lo.to_numpy(),100*a.hi.to_numpy(),color=TEAL,alpha=.2,lw=0)
    ax.set_ylabel('Recovered in at least one visit (%)')
    ax.set_title(f'{int(a.N.iloc[0]):,} distinct white dwarf candidates',color=INK)
    ax.annotate(f'{100*a.loc[1,"rate"]:.1f}% for Earth size',xy=(1,100*a.loc[1,'rate']),xytext=(.32,65),
                arrowprops=dict(arrowstyle='->',color=INK),color=INK,weight='bold')
    for (lbl,part),c in zip(b[b.group=='aperture'].groupby('level'),[TEAL,ORANGE]):
        h.plot(part.radius,100*part.rate,'o-',lw=2,color=c,label=lbl.capitalize()+' of aperture light')
    h.legend(frameon=False,fontsize=9,loc='upper left')
    h.set_title('Target contribution in the cleanest visit',color=INK)
    fig.text(.05,.048,'The shaded band resamples stars 10,000 times. Unfavorable viewing angles would make detection much rarer in a real population.',
             fontsize=10.4,color=INK)
    fig.savefig(RESULT/'disk_response.png')


if __name__=='__main__':figure(*aggregate())
