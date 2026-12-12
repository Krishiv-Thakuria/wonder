"""Offline numerical checks for the December 2026 identification supplement."""
import csv
from collections import defaultdict
from math import isclose
from statistics import median

from identity_catalog import OUT, FRAMES, TARGET
from identity_compare import separation, observed

def read(file):
    with (OUT/file).open() as f:
        return list(csv.DictReader(f))

def check():
    exposures={h['ff']:h for h in FRAMES}
    candidates=defaultdict(list)
    for row in read('catalog.csv'):
        key=row['service'],row['ff']
        dist=separation(observed(exposures[row['ff']]),(float(row['ra']),float(row['dec'])))
        assert isclose(dist,float(row['sep']),abs_tol=1.e-6)
        candidates[key].append((dist,row['name']))
    fields=read('fields.csv')
    assert len(fields)==len(candidates)==32
    for row in fields:
        pairs=sorted(candidates[row['service'],row['ff']])
        assert pairs[0][1]==TARGET and pairs[1][1]==row['other']
        assert isclose(pairs[1][0],float(row['other_sep']))
    assert {h['ff'] for h in fields if h['service']=='skybot'}==set(exposures)
    print('Closest in all 26 SkyBoT and 6 JPL fields:',TARGET)
    rates=read('motion.csv')
    assert len(rates)==9 and all(float(r['target_rate_error'])<float(r['other_min_rate_error']) for r in rates)
    for key in ('ztf26','outer15'):
        residuals=read(key+'-mpc.csv')
        assert len(residuals)==34 and len({r['stn'] for r in residuals})==11
        offsets=[]
        for row in residuals:
            a,b=[(float(row[k+'_ra_deg']),float(row[k+'_dec_deg'])) for k in ('mpc','pred')]
            dist=separation(a,b)
            assert abs(dist-float(row['radial_arcsec']))<1.e-5
            offsets.append(dist)
        print(key,'historical errors (arcsec), median %.3f, max %.3f'%(median(offsets),max(offsets)))
        assert max(offsets)<2
    ranks={x['packed']:x for x in read('mpcorb.csv')}
    distances=read('mpcorb-distances.csv')
    assert len(distances)==len(ranks)==297
    for row in distances:
        info=ranks[row['packed']]
        d=[float(row[k]) for k in exposures]
        assert abs(median(d)-float(info['median_arcsec']))<.00006
        if info['name']==TARGET:assert max(d)<22
        else:assert min(d)>193
    print('Checked',len(ranks)*len(exposures),'MPCORB separations')
    assert len(read('horizons.csv'))==6*len(exposures)
    short=read('short-arcs.csv')
    assert len(short)==50 and short[0]['name']==TARGET
    print('Short arcs compared:',len(short))
if __name__=='__main__':check()
