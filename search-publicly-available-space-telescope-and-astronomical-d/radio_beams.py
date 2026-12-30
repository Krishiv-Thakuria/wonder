"""Apply the same narrowband and spatial screens to every available direction."""
from radio_search import OUT, FIG, MONTHS, np, pd, load_hits


def nearest(f,beam):
    order=f.argsort()
    b=beam[order]
    v=f[order]
    # Every contiguous run of the same beam has the nearest outsider
    # immediately before or after that run, including tied frequencies.
    starts=np.r_[0,np.flatnonzero(np.diff(b))+1]
    ends=np.r_[starts[1:],len(v)]
    left=np.repeat(np.r_[-np.inf,v[starts[1:]-1]],ends-starts)
    right=np.repeat(np.r_[v[ends[:-1]],np.inf],ends-starts)
    result=np.empty_like(v)
    result[order]=np.minimum(v-left,right-v)
    return result


def run():
    table=pd.read_csv(FIG/'scans.csv')
    rows=[]
    coinc=[]
    for key in MONTHS[1:]:
        obs=table[(table.month==key)&(table.beams==64)].set_index('scan')
        for scan,b,_ in load_hits(key):
            if scan not in obs.index:continue
            r=obs.loc[scan]
            v=b.hz.to_numpy()
            beam=b.beam.to_numpy()
            dist=nearest(v,beam)
            step=np.median(b.loc[b.step!=0,'slope']/b.loc[b.step!=0,'step'])
            z=abs(b.slope.to_numpy()-v*1.e-9*r.drift_per_GHz)/step
            for width in (3,10,100):
                mask=dist>width*r.df*1.e6
                counts=[np.bincount(beam[a],minlength=64) for a in
                        (z>=0,mask,z<=2,mask&(z<=2))]
                for k,(n,solo,match,both) in enumerate(zip(*counts)):
                    rows.append(dict(day=r.utc[:10],scan=scan,beam=k,channels=width,
                              total=n,alone=solo,motion=match,passes=both))
            for i in np.flatnonzero((beam==0)&(z<=2)):
                l=(beam!=0)&(abs(v-v[i])<=r.df*3.e6)
                coinc.append(dict(day=r.utc[:10],scan=scan,hz=v[i],drift=b.slope.iloc[i],snr=b.snr.iloc[i],
                      closest_hz=dist[i],n_beams=np.unique(beam[l]).size,
                      same_slope=np.unique(beam[l&(abs(b.slope.to_numpy()-b.slope.iloc[i])<=step*2.01)]).size))
    all_counts=pd.DataFrame(rows)
    # Total over scans at each beam index (the corresponding stars can change).
    g=all_counts.groupby(['day','channels','beam'])[['total','alone','motion','passes']].sum().reset_index()
    g.to_csv(FIG/'beam_tests.csv',index=False)
    c=pd.DataFrame(coinc)
    c.to_csv(OUT/'crossbeam.csv',index=False)
    print(c.groupby('day')[['n_beams','same_slope']].agg(['min','median','max']))
    for key,p in g.groupby(['day','channels']):
        v=p.loc[p.beam==0,'passes'].iloc[0]
        other=p[p.beam!=0].passes
        print(key,'Atlas',v,'vs',other.min(),other.median(),other.max(),'as high',sum(other>=v))
    print(c.query('day=="2025-12-19" and closest_hz>4.8').nlargest(4,'snr').to_string(index=False))
    q=c[c.day<'2025-12-01']
    print('Nov with exact frequency elsewhere',(q.closest_hz<.001).sum(),'same slope',(q.same_slope>=1).sum())


if __name__=='__main__':run()
