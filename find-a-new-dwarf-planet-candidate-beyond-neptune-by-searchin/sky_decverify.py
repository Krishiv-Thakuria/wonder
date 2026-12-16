"""Reconstruct southern prediction counts and the nine unshifted tests."""
from sky_deccombine import *
from pathlib import Path
packet=Path('measurements/southern-forecast')

def export():
    h=collect()
    packet.mkdir(exist_ok=True,parents=True)
    h.to_csv(packet/'visits.csv',index=False)
    table=pd.DataFrame([json.loads(p.read_text()) for p in sorted(dest.glob('*.json'))])
    table.to_csv(packet/'summary.csv',index=False)
    seeds=pd.read_csv(out/'seeds.csv.gz').loc[h[h.control==0].trial.unique()]
    raw=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    raw=raw[raw.uid.isin(set(map(int,' '.join(seeds.ids).split())))]
    seeds.to_csv(packet/'seeds.csv',index_label='trial')
    raw.to_csv(packet/'original.csv',index=False)
    files=sorted((dest/'lookup').glob('*.csv'))
    if files:pd.concat([pd.read_csv(f) for f in files],ignore_index=True).to_csv(packet/'known.csv',index=False)
    pd.read_csv(dest/'frames.csv').to_csv(packet/'frames.csv',index=False)

def replay():
    h=pd.read_csv(packet/'visits.csv')
    table=pd.read_csv(packet/'summary.csv')
    s=pd.read_csv(packet/'seeds.csv').set_index('trial')
    d=pd.read_csv(packet/'original.csv',dtype={'code':str,'source':str})
    a=pd.read_csv(packet/'frames.csv')
    print('fields',len(table),'counts',np.sum([json.loads(k) for k in table.counts],axis=0))
    print('matches',h.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    print('input',len(s),'seeds',len(d),'positions',len(a),'extra exposures')
    # Test the three low-precision entries separately by increasing their positional errors.
    b=measure(a)
    c=a.rename(columns={'ra_img':'ra','decl_img':'dec'}).copy()
    c['mjd']=c.date+c.exp_time/172800.
    c['V']=c.mag_psf+c['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68})
    c['sig']=np.hypot(.095,.77*c.e_mag_psf)
    c['standard']=c.image_id.isin(b.image_id)
    assert c.image_id.is_unique and len(c)==11 and c.standard.sum()==8
    t=test(h,s,d,c)
    t['standard']=t.id.isin('SM'+b.object_id.astype(str))
    print(t[['trial','n','distinct','miss','sigma','rms','p','H','q','standard']].round(4).to_string(index=False))
    k=pd.read_csv(packet/'known.csv')
    k['residual']=AS*norm(vec(k.ra,k.dec)-vec(k.jplra,k.jpldec))
    assert len(k)==6 and k.label.nunique()==3
    assert set(k.mjd.round(6))==set(d[d.uid.isin(map(int,s.loc[74087].ids.split()))].mjd.round(6))
    print(k.groupby('label').residual.agg(['min','max','size']).round(5))
    assert max(k.residual)<.30 and len(t)==9 and t.p.max()<.01
    return t
if __name__=='__main__':replay()
