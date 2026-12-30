"""Check the archive variants, snapshot file fingerprints and reconcile counts."""
from radio_data import CACHE, OUT, FIG, MONTHS, digest, convert, np, pd


def rows(key):
    convert(key)
    with np.load(OUT/(key+'.npz')) as data:
        d=pd.DataFrame(dict(data))
    return d


def duplicates():
    # Compare all six retained columns including the stored S/N precision.
    # Sorting in a common order avoids depending on the archive row order.
    d=rows(MONTHS[0])
    q=rows(MONTHS[1])
    u=d.drop_duplicates()
    print('Nov raw, unique, cleaned',len(d),len(u),len(q),flush=True)
    keys=list(q.columns)
    assert u.sort_values(keys,ignore_index=True).equals(q.sort_values(keys,ignore_index=True))
    return len(d)-len(u)


def early_scans():
    d=rows('undated')
    q=rows('2025_11')
    q=q[q.tstart.astype(int)==60984]
    low=d[d.frequency<1070.]
    assert (d.tstart.astype(int)==60984).all() and not d.duplicated().any()
    keys=list(q.columns)
    assert low.sort_values(keys,ignore_index=True).equals(q.sort_values(keys,ignore_index=True))
    print('Nov 5 additional hits',len(d)-len(q),'target',sum(d.beam==0)-sum(q.beam==0))
    assert len(d)-len(q)==1289163


def audit():
    early_scans()
    extra=duplicates()
    c=pd.read_csv(FIG/'counts.csv')
    b=pd.read_csv(FIG/'beam_tests.csv')
    g=b[(b.beam==0)&(b.channels==3)].groupby('day')[['total','motion','passes']].sum()
    targets=c[c.beams==64].groupby('session')[['target','motion','both']].sum()
    np.testing.assert_array_equal(g.to_numpy(),targets.to_numpy())
    assert (c.raw==c.distinct).all()
    assert len(c)==38 and c.raw.sum()==6866899 and c.target.sum()==193710
    assert extra==339280
    assert c.loc[c.session=='2025-12-19','both'].sum()==29
    print('All scan, beam and duplicate checks passed.')
    paths=[CACHE/('atlas_hits_'+key+'.json.gz') for key in MONTHS]
    paths.append(CACHE/'atlas_hits.json.gz')
    paths.extend(CACHE/(n+'.csv') for n in ('lband','sband','pks10cm','hosts'))
    paths.extend(sorted(CACHE.glob('HIP25486_*_alt.png')))
    assert len(paths)==13,'Run radio_preview.py first'
    # JPL response headers carry generation times so only hash the data rows.
    files=[dict(name=p.name,portion='full file',bytes=p.stat().st_size,sha256=digest(p)) for p in paths]
    from hashlib import sha256
    for p in sorted(CACHE.glob('3i-*.txt')):
        body=p.read_bytes().split(b'$$SOE')[1].split(b'$$EOE')[0]
        files.append(dict(name=p.name,portion='between SOE and EOE markers',bytes=len(body),
                          sha256=sha256(body).hexdigest()))
    pd.DataFrame(files).to_csv(FIG/'input_versions.csv',index=False)


if __name__=='__main__':audit()
