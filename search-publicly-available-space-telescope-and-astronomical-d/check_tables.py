"""Quick offline consistency checks on the published numbers, standard library only.

These checks compare related derived products. They cannot verify the raw
data or act as independent confirmation of the astrophysical interpretation.
"""
import csv
import math
from pathlib import Path
import re
from statistics import median


ROOT=Path(__file__).resolve().parent
F=ROOT/'findings'


def rows(name):
    with (F/(name+'.csv')).open(newline='',encoding='utf8') as src:
        return list(csv.DictReader(src))


def count(d,key):
    return len({r[key] for r in d})


def check():
    if not __debug__:
        raise RuntimeError('Run without -O so that assertions are active')
    survey=rows('observations')
    assert len(survey)==count(survey,'product')==4375
    assert count(survey,'tic')==2097 and count(survey,'GaiaEDR3')==2083
    assert sum(int(r['good']) for r in survey)==70737186
    assert {int(r['sector']) for r in survey}==set(range(90,110))
    products={(r['tic'],r['sector']) for r in survey}
    assert len(products)==len(survey)
    for name in ['isolated','short_peaks','long_peaks','long_edges','pixels','hour_peaks','hour_pixels']:
        assert all((r['tic'],r['sector']) in products for r in rows(name)),name
    controls=rows('controls')
    assert len(controls)==5 and max(abs(float(r['error_minutes'])) for r in controls)*60<19
    assert all(float(r['single'])<7.5 and float(r['periodic'])>=8 for r in controls)
    events=rows('isolated')
    assert len(events)==1175 and sum(r['sign']=='1' for r in events)==463
    edges=rows('long_edges')
    assert len(edges)==57 and sum(float(r['restricted'])>=8 for r in edges)==28
    assert sum(int(r['N']) for r in rows('sparse_null'))==8000
    print('Survey identifiers, accepted samples, two controls and gap tests passed.')

    table=rows('disk_response')
    strata=rows('disk_groups')
    assert len(table)==6
    for r in table:
        n=int(r['N'])
        k=int(r['recovered'])
        assert n==1859 and math.isclose(float(r['rate']),k/n,abs_tol=1e-8)
        assert float(r['lo'])<=k/n<=float(r['hi'])
        if float(r['radius'])==1:assert k==323
        for tag in ('visits','impact','period_group','aperture'):
            a=[v for v in strata if v['group']==tag and float(v['radius'])==float(r['radius'])]
            assert sum(int(v['N']) for v in a)==n and sum(int(v['recovered']) for v in a)==k
            weighted=sum(float(v['weighted'])*int(v['N']) for v in a)/n
            assert math.isclose(float(r['weighted']),weighted,abs_tol=1e-9)
    print('All six radii agree across four independent tabulations of the same trials.')

    times=[r for r in rows('eclipse_times') if r['used']=='True']
    test=rows('held_out')
    assert len(test)==len(times)==91
    assert sorted(r['center_btjd'] for r in test)==sorted(r['center'] for r in times)
    assert max(abs(float(r['miss_min'])) for r in test if r['secondary']=='0')<5.66
    images=rows('eclipse_positions')
    assert len(images)==20 and all(float(r['host_pixels'])<float(r['wd_pixels']) for r in images)
    mid=[r for r in rows('midpoint_pixels') if float(r['phase'])==.5]
    assert len(mid)==8 and sum(int(r['n']) for r in mid)==76
    assert all(min(float(r['contrast']),float(r['gaussian_contrast']))>0 for r in mid)
    utc=rows('utc_predictions')
    expected=rows('forecasts')
    assert len(utc)==len(expected)==42
    for r,v in zip(utc,expected):
        assert all(r[key]==v[key] for key in ['host','cycle','event','BJD_TDB'])
    print('All 91 withheld timings, source positions, midpoint fits and 42 forecasts passed.')

    peaks=rows('hour_peaks')
    dim={r['tic'] for r in peaks if r['sign']=='1'}
    assert len(dim)==13 and len({r['tic'] for r in peaks if r['sign']=='-1'})==47
    assert dim=={r['tic'] for r in rows('hour_pixels')}
    tracks=rows('hour_tracks')
    assert len(tracks)==63 and count(tracks,'tic')==7
    assert dim=={r['tic'] for r in tracks}|{'404156391','872529354','22868366','392508661','119176451','373261269'}
    for row in rows('track_motion'):
        field=[r for r in tracks if r['tic']==row['tic']]
        assert len(field)==9
        assert median(float(r['scaled_arcsec']) for r in field)<6
        assert median(float(r['reversed_arcsec']) for r in field)>38
        assert float(row['omit_angle_max'])<3.3
    print('All 13 hour-scale fields and seven additional asteroid comparisons passed.')

    for path in re.findall(r'\]\((findings/[^)]+)\)',(ROOT/'README.md').read_text()):
        assert (ROOT/path).is_file(),path
    print('All README links to local findings resolve.')


if __name__=='__main__':check()
