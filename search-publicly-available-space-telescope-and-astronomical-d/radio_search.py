"""Look for unresolved constant-frequency carriers following the comet range rate."""
from radio_orbit import scans, FIG, OUT, MONTHS, LIGHT, np, pd


def load_hits(key):
    # The undated file contains the first two Nov 5 scans across a wider
    # band. radio_audit verifies that it includes every monthly row from
    # these scans. Keep the original time reference for the orbit model.
    if key=='2025_11':
        yield from blocks('undated')
    for j,b,n in blocks(key):
        if key=='2025_11' and j<=2:continue
        yield j,b,n


def blocks(key):
    meta=scans(key)
    a=np.load(OUT/(key+'.npz'))
    times=np.sort(meta.tstart.unique())
    where=meta.drop_duplicates('tstart').set_index('tstart').loc[times,'scan'].to_numpy()
    t=a['tstart']
    ids=np.searchsorted(times,t)
    assert np.array_equal(times[ids],t)
    visits=where[ids]
    order=np.argsort(visits,kind='stable')
    edges=np.searchsorted(visits[order],np.arange(1,visits.max()+2))
    freq=a['frequency']*1.e6
    beam=a['beam']
    slope=a['driftRate']
    snr=a['snr']
    idx=a['driftSteps']
    for j,(i,k) in enumerate(zip(edges,edges[1:]),1):
        sub=order[i:k]
        block=pd.DataFrame(dict(beam=beam[sub],hz=freq[sub],mjd=t[sub],slope=slope[sub],
                       step=idx[sub],snr=snr[sub]))
        # A duplicate entry is never independent evidence.
        yield j,block.drop_duplicates(),k-i


def distances(a,b):
    v=np.sort(b)
    if not len(v):return np.full(len(a),np.inf)
    k=np.searchsorted(v,a)
    return np.minimum(abs(a-v[np.maximum(k-1,0)]),abs(a-v[np.minimum(k,len(v)-1)]))


def score(b,r):
    target=b[b.beam==0].copy()
    others=b[b.beam!=0]
    f=target.hz.to_numpy()
    predicted=r.drift_per_GHz*f*1.e-9
    # Drift grid inferred from the shift in frequency bins and verified on
    # the recorded nonzero slopes rather than assumed from the scan length.
    nz=b.step!=0
    spacing=np.median(b.slope[nz]/b.step[nz])
    assert np.allclose(b.slope,b.step*spacing)
    rv=r.rv_ms+r.accel*(target.mjd.to_numpy()-r.mjd)*86400
    target['expected']=predicted
    target['drift_grid']=spacing
    target['residual_steps']=(target.slope-predicted)/spacing
    target['other_hz']=distances(f,others.hz.to_numpy())
    target['isolated']=(target.other_hz>3*r.df*1e6) & (r.beams>1)
    target['rest_hz']=f/(1-rv/LIGHT)
    target['session']=r.utc[:10]
    target['scan']=r.scan
    target['beams']=r.beams
    target['utc']=r.utc
    target['match']=abs(target.residual_steps)<=2
    return target


def run():
    obs=pd.read_csv(FIG/'scans.csv')
    rows=[]
    data=[]
    for key in MONTHS[1:]:
        scans_here=obs[obs.month==key].set_index('scan',drop=False)
        for j,b,raw in load_hits(key):
            if j not in scans_here.index:
                print('calibration',key,j,len(b),flush=True)
                continue
            r=scans_here.loc[j]
            q=score(b,r)
            data.append(q)
            rows.append(dict(utc=r.utc,session=r.utc[:10],scan=j,beams=r.beams,raw=raw,
                distinct=len(b),target=len(q),fmin_mhz=q.hz.min()/1e6,fmax_mhz=q.hz.max()/1e6,
                drift_grid=q.drift_grid.iloc[0],motion=q.match.sum(),isolated=q.isolated.sum(),
                both=(q.match&q.isolated).sum(),opposite=(abs(q.slope+q.expected)<=2*q.drift_grid).sum()))
    d=pd.DataFrame(rows)
    print(d.groupby('session')[['raw','distinct','target','motion','opposite','isolated','both']].sum().to_string())
    d.to_csv(FIG/'counts.csv',index=False,float_format='%.12g')
    a=pd.concat(data,ignore_index=True)
    np.savez(OUT/'on.npz',**{k:a[k].to_numpy() for k in a.columns if k not in ['utc','session']},
             day=a.session.str.replace('-','').astype(int).to_numpy())
    z=a[a.match&(a.isolated|(a.beams==1))].copy()
    z['other_hz']=z.other_hz.replace(np.inf,np.nan)
    z.to_csv(FIG/'motion_hits.csv',index=False,float_format='%.15g')
    print(z.nlargest(5,'snr')[['session','scan','hz','slope','expected','snr']].to_string(index=False))


if __name__=='__main__':run()
