"""Reconstruct extra visits and omit each independent night after an NSC hit."""
import numpy as np,pandas as pd
import subprocess,argparse,time
from survey_back import folder,survey_type
from survey_api import ROOT
from all_fourth import catalog
from refit import makefit
from sky import rows,stations,AS,vec,norm,elements,observer,tdb
from known import Catalog
from survey_expected import exact
from verify_visits import residual


def compile_search():
    for name,opts in [('other',[]),('other-nsc',['-DSURVEY_WINDOW'])]:
        binary=(folder/name).resolve()
        subprocess.run(['c++','-O3','-std=c++17',*opts,'all_fourth.cpp','-o',str(binary)],check=True)


def extra(tag,w):
    f=folder/(tag+'-audit.bin')
    with f.open('wb') as fp:
        for r in w.itertuples():
            b=np.load(folder/f'{tag}-{r.seed}.npz')
            np.r_[b['state'],b['epoch'],-1.,-1.,-1.].astype('f8').tofile(fp)
    hits=[]
    for kind,file in [('other',catalog()),('other-nsc',folder/'survey.bin')]:
        out=folder/f'{tag}-{kind}.csv'
        binary=(folder/kind).resolve()
        subprocess.run([str(binary),str(file),str(f),str(out),'9','both'],check=True)
        hits.append(pd.read_csv(out))
    return hits


def run(tag,cat):
    v=pd.read_csv(folder/(tag+'-result.csv'))
    w=v[(v.held<.60)&(v.other<2.)&(v.rms<.30)&(v.q>15)&(v.a>0)&(v.r>28)].reset_index(drop=True)
    print('checking',tag,len(w),flush=True)
    path=folder/(tag+'-audit.csv')
    if not len(w):
        path.write_text('seed,hold\n')
        return
    it,ns=extra(tag,w)
    inputs=rows()
    decam=np.memmap(folder/'obs.bin',dtype=survey_type,mode='r')
    out=[]
    for r in w.itertuples():
        b=np.load(folder/f'{tag}-{r.seed}.npz')
        train=b['train']
        x=np.r_[train,b['additional'],b['extra']]
        x.sort(order='mjd')
        f=makefit(x,float(b['epoch']),b['state'])
        epoch=np.cumsum(np.diff(x['mjd'],prepend=x['mjd'][0])>.55)
        new=[]
        for catdata,hits in [(inputs,it),(decam,ns)]:
            z=catdata[hits[hits.seed==r.Index].row.to_numpy(dtype=int)]
            if not len(z):continue
            z=z[np.min(abs(z['mjd'][:,None]-x['mjd']),axis=1)>.55]
            if not len(z):continue
            z=z[np.isin(z['code'],list(stations()))]
            if not len(z):continue
            err=residual(f,z)
            for a,h in zip(z,err):
                if h<3.:new.append((a['name'].decode().strip(),a['mjd'],h))
        omitted=[]
        matched=[]
        counts=[]
        for k in np.unique(epoch):
            m=epoch==k
            try:
                g=makefit(x[~m],f.epoch,f.state)
                p,c,_=g.predict(x['mjd'][m],x['code'][m])
                miss=norm(vec(*p.T)-vec(x['ra'][m],x['dec'][m]))*AS
                omitted.append(np.sqrt(np.mean(miss**2)))
                counts.append(int(elements(g.state)['a']>0))
            except (ValueError,ArithmeticError,np.linalg.LinAlgError):
                omitted.append(np.inf)
                counts.append(0)
            t=x['mjd'][m][0]
            code=x['code'][m][0]
            z=cat.approx(float(tdb(t)),observer(np.array([t]),code)[0])
            sep=AS*norm(z-vec(x['ra'][m][0],x['dec'][m][0]))
            j=sep.argmin()
            if sep[j]<15:
                y=makefit_for_catalog(cat,j,x[m])
                if y<1.5:matched.append(str(cat.name[j]))
        el=elements(f.state)
        mags=x['mag']
        mags=mags[(mags>10)&(mags<30)]
        rec=dict(seed=r.seed,epochs=len(omitted),bound=sum(counts),rms=f.rms,
             hold=max(omitted),minhold=min(omitted),H=r.H,q=el['q'],inc=el['inc'],
             spread=np.ptp(mags) if len(mags)>1 else np.nan,known='|'.join(matched),
             nearby=len(new),best=min([z[2] for z in new],default=np.inf),
             more=' '.join(z[0] for z in new),old=r.labels,nsc=r.ids)
        out.append(rec)
        if new or max(omitted)<1.25:
            print(tag,r.seed,'hold',round(max(omitted),3),'inc',round(el['inc'],1),
                  'further',new[:3],'known',matched,flush=True)
    q=pd.DataFrame(out)
    q.to_csv(path,index=False)
    print('done',tag,'max withheld RMS <1',sum(q.hold<1),'extra within 1',sum(q.best<1),
          'minimum worst',round(q.hold.min(),3),flush=True)


def makefit_for_catalog(cat,j,d):
    from sky import observer,tdb,lonlat
    from orbit import Fit
    from proximity import state
    g=Fit(d['mjd'],d['code'],d['ra'],d['dec'],.2,epoch=cat.t[j])
    u,_,_=g.evaluate(state(cat,j),g.t,g.obs)
    return max(AS*norm(u-vec(d['ra'],d['dec'])))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0.)
    args=cli.parse_args()
    end=time.time()+60*args.minutes
    compile_search()
    cat=Catalog()
    while True:
        for tag in ['sparse','brief','pivot','far','lone','lone_short']:
            if not (folder/(tag+'-summary.json')).exists() or (folder/(tag+'-audit.csv')).exists():continue
            if (folder/(tag+'-result.csv')).stat().st_size<15:continue
            run(tag,cat)
        if time.time()>=end or (ROOT/'halt').exists():break
        time.sleep(45)
