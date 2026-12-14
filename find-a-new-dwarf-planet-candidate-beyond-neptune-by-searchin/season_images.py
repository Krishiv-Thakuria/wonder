"""Check held images for multi-year five-point paths without refitting."""
from season_fifth import outdir,Fit,np,pd
from fink_tests import images
from survivor_refs import score as reference
from legacy import request,frames,score
import time,argparse,re


def model(tag):
    if not re.fullmatch('[0-9]{4}-[0-9]+-[0-9]+',tag):raise ValueError(tag)
    s=np.load(outdir/(tag+'.npz'))
    d=pd.read_csv(outdir/(tag+'.csv'))
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=float(s['epoch']),limits=(54500,61900))
    f.state,f.cov=s['state'],s['cov']
    return f,d


def survey(tag,limit):
    f,d=model(tag)
    folder=outdir/(tag+'-ps1')
    folder.mkdir(exist_ok=True)
    images(f,folder,limit)


def coadd(tag):
    _,d=model(tag)
    result=[]
    for r in d.itertuples():
        try:
            v=reference('nsc-'+str(r.id),(r.ra,r.dec))
            print(tag,r.id,'score',v.get('score'),flush=True)
            result.append(dict(id=r.id,mjd=r.mjd,**v))
            pd.DataFrame(result).to_csv(outdir/(tag+'-reference.csv'),index=False)
        except Exception as e:
            print('failed',r.id,str(e)[:120],flush=True)
            time.sleep(5)


def visits(tag,limit):
    _,d=model(tag)
    p=pd.read_csv(outdir/'support'/(tag+'-pred.csv'))
    p=p[(p.margin>1)&(p.sigma<1)&(p.cam<.90)].copy()
    p=p.sort_values(['sigma','margin'],ascending=[True,False])
    p['repeat']=p.groupby(p.mid.astype(int)).cumcount()
    p=p.sort_values(['repeat','sigma','cam'])
    out=[]
    for r in p.head(limit).itertuples():
        label='season-'+tag+'-'+str(r.expnum)
        try:
            path=request(label,r.ra,r.dec,size=144)
            rows=[]
            for frame in frames(path):
                meas=score(frame,[r.ra,r.dec])
                if meas is None:continue
                target=meas['exp']==r.expnum
                rows.append(dict(expected=r.expected,pred_exp=r.expnum,target=target,
                             sigma=r.sigma,**meas))
            for row in rows:
                if row['target']:
                    print(tag,r.expnum,'expected',round(r.expected,2),'signal',round(row['sn'],3),
                        'sigma',round(r.sigma,3),'limit5',round(row['cal']-2.5*np.log10(5*row['err']),2),
                        'other visits',len(rows)-1,flush=True)
            if not any(q['target'] for q in rows):print(tag,r.expnum,'missing',flush=True)
            out.extend(rows)
            if out:pd.DataFrame(out).to_csv(outdir/(tag+'-legacy.csv'),index=False)
        except Exception as e:
            print('failed',r.expnum,str(e)[:90],flush=True)
            time.sleep(10)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag')
    p.add_argument('mode',choices=['ps1','legacy','reference'])
    p.add_argument('--limit',type=int)
    a=p.parse_args()
    if a.mode=='ps1':survey(a.tag,a.limit or 64)
    if a.mode=='legacy':visits(a.tag,a.limit or 12)
    if a.mode=='reference':coadd(a.tag)
