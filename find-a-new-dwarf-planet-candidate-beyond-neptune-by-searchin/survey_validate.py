"""Choose high-margin independent exposures and test the frozen reverse paths."""
from pathlib import Path
import argparse,time
import numpy as np,pandas as pd
from survey_conflicts import shortlist,folder,ROOT
from survey_fields import exposures
from sky import vec,norm,AS
from refit import makefit
from legacy import request,frames,score

dest=folder/'tests'


def forecasts(r,e):
    b=np.load(folder/(r.key+'.npz'))
    x=np.r_[b['train'],b['extra'],b['additional']]
    f=makefit(x,float(b['epoch']),b['state'])
    use=np.min(abs(e.mid.to_numpy()[:,None]-x['mjd']),axis=1)>2.
    dirs=vec(x['ra'],x['dec'])
    center=dirs.mean(axis=0)
    center/=norm(center)
    # Conservative spatial prefilter before propagation at individual epochs.
    dist=norm(vec(e.ra,e.dec)-center)*AS/3600
    use&=dist<max(norm(dirs-center)*AS/3600)+16
    a=e[use].copy()
    xy,c,_=f.predict(a.mid.to_numpy(),'W84')
    a['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    a['off']=norm(vec(*xy.T)-vec(a.ra,a.dec))*AS/3600
    a['ra0'],a['dec0']=xy.T
    v=x['mag']
    mag=np.median(v[(v>13)&(v<30)])
    a['expected']=mag-a['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.10})
    a['margin']=a.depth95-a.expected
    q=a[(a.off<.84)&(a.sigma<.6)&(a.margin>1.)&(a.fwhm<1.6)].copy()
    q['key']=r.key
    q['hold']=r.hold
    q['inc']=r.inc
    q['H']=r.H
    q['rank']=q.margin.clip(upper=3)-2*q.sigma-q.off*.4
    return q.sort_values('rank',ascending=False).drop_duplicates('expnum')


def targets(e):
    x=shortlist()
    if not len(x):return
    for r in x.itertuples():
        if r.H>5.95 or r.spread>2.3 or r.hold>.85:continue
        file=dest/(r.key+'.csv')
        if file.exists():continue
        q=forecasts(r,e)
        q.to_csv(file,index=False)
        print('potential',r.key,len(q),flush=True)


def assess(r):
    url='reverse-'+folder.name+'-'+r.key+'-'+str(r.expnum)
    path=request(url,r.ra0,r.dec0,size=144)
    for frame in frames(path):
        if frame[0]['expnum']!=r.expnum:continue
        z=score(frame,[r.ra0,r.dec0])
        if not z:continue
        if abs(z['mjd']-r.mid)>.0002:raise ValueError('time mismatch')
        return dict(sn=z['sn'],limit=z['cal']-2.5*np.log10(z['err']*5),ctrl=z['exceed'],n=z['n'])
    return {}


def run(limit,minutes):
    end=time.time()+minutes*60
    e=exposures()
    e['mid']=e.mjd+e.exptime/172800
    dest.mkdir(exist_ok=True)
    file=folder/'image-checks.csv'
    out=pd.read_csv(file).to_dict('records') if file.exists() else []
    done=set((a['key'],a['expnum']) for a in out)
    while True:
        targets(e)
        a=[pd.read_csv(p) for p in dest.glob('*.csv')]
        if a:
            x=pd.concat(a,ignore_index=True)
            if (folder/'veto.csv').exists():
                table=pd.read_csv(folder/'veto.csv')
                if 'distance' in table:
                    x=x[~x.key.isin(table[table.distance<.45].key)].copy()
            x=x.sort_values(['key','rank'],ascending=[True,False]).drop_duplicates(['key','expnum'])
            x['repeat']=x.groupby('key').cumcount()
            x=x.sort_values(['repeat','hold','rank'],ascending=[True,True,False])
            for r in x[x.repeat<3].itertuples():
                if (r.key,r.expnum) in done:continue
                if len(out)>=limit or (minutes and time.time()>end) or (ROOT/'halt').exists():return
                row=dict(key=r.key,expnum=r.expnum,band=r.filter,ra=r.ra0,dec=r.dec0,
                         sigma=r.sigma,expected=r.expected,margin=r.margin)
                try:row.update(assess(r))
                except Exception as exc:
                    row.update(error=type(exc).__name__)
                    time.sleep(22)
                print('pixel',r.key,r.expnum,row.get('sn'),row.get('error'),flush=True)
                done.add((r.key,r.expnum))
                out.append(row)
                pd.DataFrame(out).to_csv(file,index=False)
        if time.time()>=end or (ROOT/'halt').exists():return
        time.sleep(60)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=32)
    p.add_argument('--minutes',type=float,default=0)
    a=p.parse_args()
    run(a.limit,a.minutes)
