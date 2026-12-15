"""Test each grouped PS1 path against the actual exposure times and positions."""
import time,json,argparse
import requests
import numpy as np,pandas as pd
from pan_refit import expand,solve,retrieve,out,saved,Fit,site,vec,norm,AS,states
from pan_closer import where,ROOT


def check(s,p,d):
    t=expand(p,d)
    # The time stored on a mean object is not necessarily a visit.
    f=Fit(p.mjd.values,site,p.ra.values,p.dec.values,.14,epoch=s.epoch,
          limits=(min(t.mjd.min(),p.mjd.min())-1,max(t.mjd.max(),p.mjd.max())+1)).solve(s[states].to_numpy(dtype=float))
    pos=f.predict(t.mjd.values,site)[0]
    t['miss']=AS*norm(vec(*pos.T)-vec(t.ra,t.dec))
    t['time_gap']=abs(t.mjd-t.mean_mjd)
    report=t.groupby('objID').agg(dict(mjd=['min','max'],time_gap='min',miss='min',used='sum'))
    print('mean path',s.nearest,round(s.sep,2),'arcsec away','r',round(s.r,2),'rms',round(f.rms,4),flush=True)
    print(report.round(4).to_string(),flush=True)
    duplicates=[]
    for image,q in t.groupby('imageID'):
        if q.objID.nunique()<=1:continue
        xyz=vec(q.ra,q.dec)
        gap=np.max(AS*norm(xyz-xyz[0]))
        print('simultaneous',image,'mjd',q.mjd.iloc[0],'separation',round(gap,3),flush=True)
        if gap>2:duplicates.append(image)
    result=dict(groups=len(p),missing=len(p)-t[t.used].objID.nunique(),same_image=len(duplicates),
                max_gap=round(t.groupby('objID').time_gap.min().max(),6),
                max_miss=round(t.groupby('objID').miss.min().max(),5))
    if not result['missing'] and not duplicates:
        _,x,b,g=solve(s,p,d)
        result.update(rms=g.rms,night=x.night_error.max(),season=x.season_error.max(),motion=len(b),
                      better=int((b.miss<b.observed).sum()) if len(b) else 0)
    print(result,flush=True)
    return t,result


def review(i,k,base,live):
    if live:
        row,p,d=retrieve(i,k,base)
        p=p.reset_index()
        w=base/f'{i:03d}'
    else:w=saved
    tag=f'pan-{i}-{k}-'
    if live:
        for key,x in [('means',p),('detections',d),('state',pd.DataFrame([row]))]:
            x.to_csv(w/(tag+key+'.csv'),index=False)
    else:
        p,d,a=[pd.read_csv(w/(tag+key+'.csv')) for key in ['means','detections','state']]
        row=a.iloc[0]
    t,r=check(row,p,d)
    if live:
        t.to_csv(w/(tag+'timestamps.csv'),index=False)
        (w/(tag+'review.json')).write_text(json.dumps(r,default=lambda x:x.item()))
    return r


def run(minutes):
    end=time.monotonic()+minutes*60
    skipped=set()
    while True:
        for base in (out,where):
            for p in sorted(base.glob('*/orbits.csv')):
                if not (p.parent/'stats.json').exists():continue
                i=int(p.parent.name)
                if i<6:continue
                for k in range(len(pd.read_csv(p))):
                    if (ROOT/'halt').exists() or (base/'stop').exists():return
                    if (p.parent/f'pan-{i}-{k}-review.json').exists() or (p,k) in skipped:continue
                    print('review',base.name,i,k,flush=True)
                    try:review(i,k,base,True)
                    except (requests.RequestException,ValueError,OverflowError,np.linalg.LinAlgError) as e:
                        print('problem',i,k,repr(e)[:140],flush=True)
                        if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                        skipped.add((p,k))
                        time.sleep(40)
        if time.monotonic()>end:return
        time.sleep(55)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--live',action='store_true')
    cli.add_argument('--minutes',type=float,default=0)
    arg=cli.parse_args()
    if arg.live:run(arg.minutes)
    else:
        a=review(8,0,out,False)
        b=review(5,0,where,False)
        assert a['missing']==1 and a['same_image']==2
        assert b['better']==7 and b['night']<.08
