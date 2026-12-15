"""Independent identification and fast-motion vetoes for multi-year links."""
import time,argparse
import requests
import numpy as np,pandas as pd
from sky import elements, norm, vec, AS
from known import Catalog
from season_fifth import outdir, ROOT
from survey_expected import exact


def summarize(cat,fn):
    tag=fn.stem
    d=pd.read_csv(fn.with_suffix('.csv'))
    fit=np.load(fn)
    e=elements(fit['state'])
    x=pd.read_csv(outdir/(tag[:4]+'-extra.csv'))
    s=x[(x.seed==int(tag.split('-')[1]))&(x.extra==int(tag.split('-')[2]))].iloc[0]
    j=d.iloc[0]
    near,offset=cat.near(j.mjd,'W84',j.ra,j.dec,1)[0]
    residual=np.inf
    if offset<600:
        k=np.flatnonzero(cat.name==near)[0]
        pred,_=exact(cat,k,d.mjd.values)
        residual=np.max(AS*norm(vec(*pred.T)-vec(d.ra,d.dec)))
    return dict(tag=tag,dist=e['r'],peri=e['q'],inc=e['inc'],H=s.H,rms=s.rms,maximum=s.maximum,
                magnitude=d.V.median(),scatter=d.V.std(),arc=np.ptp(d.mjd),
                groups=int(sum(np.diff(d.mjd.sort_values())>140)+1),
                nearest=near,approx=offset,known_max=residual,
                ids=' '.join(sorted(d.id)))


def lookup(r,site,station="W84"):
    path=site/(r.id+'.txt')
    if path.exists() and path.stat().st_size>0:return path.read_text()
    q={'-ep':round(r.mjd+2400000.5,8),'-ra':r.ra,'-dec':r.dec,
       '-rs':30,'-mime':'text','-output':'basic','-observer':station,'-filter':0}
    t=requests.get('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',params=q,timeout=(20,80))
    t.raise_for_status()
    if t.status_code==204:
        # No table returned for this cone. Do not treat this as a veto
        # or as evidence of novelty.
        path.write_text('# HTTP 204, no table returned\n')
        return path.read_text()
    if not t.text.lstrip().startswith('# Flag'):raise ValueError('missing response')
    path.write_bytes(t.content)
    return t.text


def hits(d,site):
    matches=[]
    for r in d.itertuples():
        file=site/(r.id+'.txt')
        if not file.exists():continue
        for line in file.read_text().splitlines():
            if line.startswith('#') or line.count('|')<9:continue
            row=[item.strip() for item in line.split('|')]
            try:
                offset=float(row[7])
                speed=np.hypot(float(row[8]),float(row[9]))
                if offset<1.25 and speed>6 and abs(float(row[5])-r.V)<2:
                    matches.append(dict(source=r.id,object=row[1],number=row[0],speed=speed,
                                        offset=offset,deltaV=float(row[5])-r.V))
            except ValueError:continue
    return sorted(matches,key=lambda x:x['offset'])


def watch(minutes,cap,allow):
    end=time.time()+60*minutes
    site=ROOT/'skybot'
    site.mkdir(exist_ok=True)
    cat=Catalog()
    stats={}
    checked=set()
    attempts=0
    last=0.
    while True:
        for fn in sorted(outdir.glob('*.npz')):
            if fn.stem in stats or not fn.with_suffix('.csv').exists():continue
            stats[fn.stem]=summarize(cat,fn)
        if not stats:break
        a=pd.DataFrame(stats.values()).sort_values(['groups','rms'],ascending=[False,True])
        pending=[]
        ident=[]
        for s in a.itertuples():
            d=pd.read_csv(outdir/(s.tag+'.csv'))
            matches=hits(d,site)
            if matches:
                ident.extend(dict(tag=s.tag,**hit) for hit in matches)
                continue
            if s.known_max<1 or s.peri<15:continue
            order=d.sort_values(['flags','V'])
            for r in order.itertuples():
                if r.id in checked:continue
                path=site/(r.id+'.txt')
                if path.exists() and path.stat().st_size>0:continue
                pending.append((s.tag,r))
                break
        a['fast']=a.tag.isin({r['tag'] for r in ident})
        a.to_csv(outdir/'audit.csv',index=False)
        if ident:pd.DataFrame(ident).to_csv(outdir/'veto.csv',index=False)
        if not allow or (ROOT/'halt').exists() or attempts>=cap:break
        if minutes>0 and time.time()>end:break
        if not pending:
            if minutes<=0:break
            time.sleep(45)
            continue
        tag,r=pending[0]
        checked.add(r.id)
        try:
            time.sleep(max(0,last+13-time.time()))
            attempts+=1
            lookup(r,site)
            info=hits(pd.read_csv(outdir/(tag+'.csv')),site)
            print(tag,r.id,info[:1],flush=True)
        except Exception as e:
            print('unavailable',tag,r.id,str(e)[:90],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:break
        last=time.time()
    if stats:
        print('links',len(a),'known',sum(a.known_max<1),'fast',sum(a.fast),flush=True)
        print(a[(a.known_max>=1)&(~a.fast)&(a.peri>=15)].iloc[:12,:11].round(3).to_string(index=False))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--cap',type=int,default=30)
    cli.add_argument('--skybot',action='store_true')
    opts=cli.parse_args()
    watch(opts.minutes,opts.cap,opts.skybot)
