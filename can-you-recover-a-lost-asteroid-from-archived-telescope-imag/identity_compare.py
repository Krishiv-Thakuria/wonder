"""Compare every I41 measurement with archive ephemerides at the same epoch."""
from collections import Counter, defaultdict
from datetime import datetime
from math import cos, hypot, radians, sin, atan2, degrees, tan
import csv
import json
import re

from identity_catalog import FRAMES, OUT, TARGET, read, query

def separation(p,q):
    a,d=map(radians,p)
    b,e=map(radians,q)
    # Great-circle distance evaluated using the local bearing.
    x=cos(e)*sin(b-a)
    y=cos(d)*sin(e)-sin(d)*cos(e)*cos(b-a)
    z=sin(d)*sin(e)+cos(d)*cos(e)*cos(b-a)
    return degrees(atan2(hypot(x,y),z))*3600

def decode(text,ra=False):
    a,b,c=map(float,re.findall(r'[0-9]+(?:\.[0-9]+)?',text))
    return (a+b/60+c/3600)*(-1 if text.startswith('-') else 1)*(15 if ra else 1)

def observed(frame):
    return float(frame['ra_deg']),float(frame['dec_deg'])

def candidates(frame,service):
    data=read(frame,service)
    if service=='skybot':
        for obj in data:
            p=decode(obj['RA (hms)'],True),decode(obj['DEC (dms)'])
            distance=separation(observed(frame),p)
            # Service reports tangent-plane distance. Store great-circle distance instead.
            assert abs(3600*degrees(tan(radians(distance/3600)))-float(obj['d (arcsec)']))<0.02
            yield dict(name=obj['Name'],number=obj.get('Num',''),sep=distance,ra=p[0],dec=p[1],
                       east_h=obj['dRA (arcsec/h)'],north_h=obj['dDEC (arcsec/h)'],
                       v=obj['VMag (mag)'],uncertainty=obj['Err (arcsec)'])
    else:
        assert data['signature']['version']=='1.1'
        assert data['summary']['mpc-code']=='I41'
        assert data['n_second_pass']==len(data['data_second_pass'])
        assert abs(float(data['observer']['obs_date'].split('(')[1].split()[0])-(
            datetime.fromisoformat(frame['mid_utc']).timestamp()/86400+2440587.5))<.51/86400
        for obj in data['data_second_pass']:
            p=decode(obj[1],True),decode(obj[2])
            yield dict(name=obj[0].strip('()') if obj[0].startswith('(') else obj[0],
                       number='',sep=separation(observed(frame),p),ra=p[0],dec=p[1],
                       east_h=float(obj[7]),north_h=float(obj[8]),v=obj[6],uncertainty='')

def write(name,rows):
    with (OUT/name).open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def motion(frames,sky):
    bydate=defaultdict(list)
    for h in frames:bydate[h['mid_utc'][:10]].append(h)
    rows=[]
    for day,subset in bydate.items():
        if len(subset)<2:continue
        a,b=subset[0],subset[-1]
        hours=(datetime.fromisoformat(b['mid_utc'])-datetime.fromisoformat(a['mid_utc'])).total_seconds()/3600
        c=cos(radians((observed(a)[1]+observed(b)[1])/2))
        def rate(p,q):
            return ((q[0]-p[0])*3600*c/hours,(q[1]-p[1])*3600/hours)
        obs=rate(observed(a),observed(b))
        first,last=sky[a['ff']],sky[b['ff']]
        checks={}
        for name in first.keys() & last.keys():
            v=rate((first[name]['ra'],first[name]['dec']),(last[name]['ra'],last[name]['dec']))
            checks[name]=(hypot(v[0]-obs[0],v[1]-obs[1]),*v)
        alt=min((k for k in checks if k!=TARGET),key=lambda k:checks[k][0])
        rows.append(dict(utc_date=day,first=a['ff'],last=b['ff'],seconds=round(hours*3600,3),
                         observed_east=obs[0],observed_north=obs[1],observed_sep=separation(observed(a),observed(b)),
                         target_east=checks[TARGET][1],target_north=checks[TARGET][2],
                         target_rate_error=checks[TARGET][0],other_tracks=len(checks)-1,
                         other_best_rate=alt,other_min_rate_error=checks[alt][0]))
    write('motion.csv',rows)
    return rows

def main():
    from identity_catalog import JPL_FRAMES
    positions=[]; summaries=[]; sky={};report={}
    for service,frames in [('skybot',FRAMES),('jpl',[FRAMES[i] for i in JPL_FRAMES])]:
        count=Counter()
        for h in frames:
            cat=sorted(candidates(h,service),key=lambda p:p['sep'])
            match=next(x for x in cat if x['name']==TARGET)
            other=next(x for x in cat if x['name']!=TARGET)
            if service=='skybot':
                sky[h['ff']]={r['name']:r for r in cat}
                assert len(sky[h['ff']])==len(cat)
            count.update([r['name'] for r in cat])
            summaries.append(dict(service=service,ff=h['ff'],mid_utc=h['mid_utc'],count=len(cat),
                                  rank=cat.index(match)+1,target_sep=match['sep'],other=other['name'],
                                  other_sep=other['sep'],link=query(h,service)))
            positions.extend(dict(service=service,ff=h['ff'],**x) for x in cat)
        rows=[r for r in summaries if r['service']==service]
        nearest=min(rows,key=lambda r:r['other_sep'])
        alternatives=count.copy()
        del alternatives[TARGET]
        report[service]=dict(exposures=len(rows),unique_labels=len(count),total_candidates=sum(count.values()),
            target_nearest=sum(r['rank']==1 for r in rows),max_target_arcsec=max(r['target_sep'] for r in rows),
            nearest_other=nearest['other'],nearest_other_ff=nearest['ff'],nearest_other_arcsec=nearest['other_sep'],
            other_max_fields=alternatives.most_common(1)[0])
    motions=motion(FRAMES,sky)
    report['motion']=dict(nights=len(motions),better_than_all_others=sum(r['target_rate_error']<r['other_min_rate_error'] for r in motions),
        max_target_error=max(r['target_rate_error'] for r in motions),min_other_error=min(r['other_min_rate_error'] for r in motions))
    write('fields.csv',summaries)
    write('catalog.csv',positions)
    (OUT/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__': main()
