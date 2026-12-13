"""Re-evaluate each extra night from extend.py, including the full parent groups."""
from bridge import keys
from sky import DATA,AS,rows,vec,norm,stations,elements
from anchors import vmag
from refit import makefit
from tracks import load
from orbit import Fit
import pandas as pd,numpy as np,json,time,csv

def screen():
    d=pd.read_csv(DATA/'bridge.csv',dtype={'first':str,'second':str},keep_default_na=False)
    e=pd.read_csv(DATA/'extended.csv',dtype={'name':str,'code':str},keep_default_na=False)
    anchors=json.load(open(DATA/'anchor_ids.json'))
    df,ix=load()
    obs=rows()
    sort=np.argsort(obs['name'],kind='stable')
    names=obs['name'][sort]
    def group(item):
        name=item['name']
        sub=sort[np.searchsorted(names,name):np.searchsorted(names,name,side='right')]
        a=obs[sub]
        return sub[(a['code']==item['code'])&(abs(a['mjd']-item['mjd'])<=90.)]
    tested=set()
    parents={}
    # Retain full groups, rejecting initial motion mismatches for the additional
    # night with a generous tolerance before solving the gravitational orbit.
    tests=[]
    count=0
    for hit in e.sort_values('sep').itertuples():
        s=d.loc[hit.seed]
        m=obs[hit.row]
        if m['code'] not in stations() or not m['name'].strip(): continue
        if hit.row not in parents:parents[hit.row]=group(m)
        extra=parents[hit.row]
        before=df.loc[s.track]
        if ('t',before.start) not in parents:
            parents[('t',before.start)]=group(obs[ix[before.start]])
        train=np.unique(np.r_[anchors[s.anchor],parents[('t',before.start)]])
        test=np.setdiff1d(extra,train)
        if not len(test): continue
        key=tuple(np.sort(np.r_[train,test]))
        if key in tested:continue
        tested.add(key)
        count+=1
        if len(key)>300:continue
        # A bound object beyond 27 au cannot move hundreds of arcsec per day.
        # Use a deliberately loose cap so local astrometric scatter is allowed.
        same=obs[test]
        delta=norm(vec(same['ra'],same['dec'])-vec(m['ra'],m['dec']))*AS
        if np.any(delta>200*abs(same['mjd']-m['mjd'])+2.):continue
        tests.append((hit,train,test))
    print('unique',count,'retained',len(tests),flush=True)
    dest=DATA/'confirm.csv'
    already=set(pd.read_csv(dest).key) if dest.exists() and dest.stat().st_size else set()
    with dest.open('a') as fp:
        writer=None
        started=time.monotonic()
        for j,(hit,train,test) in enumerate(tests):
            key=f'{hit.seed}.{hit.row}'
            if key in already:continue
            s=d.loc[hit.seed]
            a,b=obs[train],obs[test]
            state=s[keys].to_numpy(dtype=float)
            result=dict(key=key,seed=hit.seed,first=s['first'],second=s.second,third=hit.name,code=hit.code,
                        mjd=hit.mjd,nt=len(train),ne=len(test),gap=hit.gap,sep=hit.sep,
                        training=np.nan,held=np.nan,sigma=np.nan,joint=np.nan,worst=np.nan,H=np.nan,
                        a=np.nan,q=np.nan,inc=np.nan,r=np.nan)
            try:
                fit=makefit(a,s.epoch,state)
                result['training']=fit.rms
                if fit.rms<.56 and elements(fit.state)['a']>0:
                    p,c,_=fit.predict(b['mjd'],b['code'])
                    err=norm(vec(*p.T)-vec(b['ra'],b['dec']))*AS
                    result.update(held=np.sqrt(np.mean(err**2)),sigma=np.sqrt(np.linalg.eigvalsh(c).max()))
                    if result['held']<100:
                        allobs=np.r_[a,b]
                        joint=makefit(allobs,s.epoch,fit.state)
                        el=elements(joint.state)
                        result.update(joint=joint.rms,worst=norm(joint.res).max(),
                                      H=vmag(allobs)-10*np.log10(el['r']),
                                      **{k:el[k] for k in ('a','q','inc','r')})
            except (RuntimeError,ValueError,np.linalg.LinAlgError,FloatingPointError):pass
            if writer is None:
                writer=csv.DictWriter(fp,fieldnames=list(result))
                if fp.tell()==0:writer.writeheader()
            writer.writerow(result)
            fp.flush()
            if j%50==0:print(j,len(tests),time.ctime(),round(time.monotonic()-started,1),flush=True)
    report()

def report():
    d=pd.read_csv(DATA/'confirm.csv')
    print('tested',len(d),'train rms <0.56',sum(d.training<.56),'joint',d.joint.count())
    ok=d[(d.a>0)&(d.r>28)&(d.joint<.3)&(d.worst<.75)]
    print('tight',len(ok),'extra >=2',sum(ok['ne']>=2))
    print(ok.nsmallest(12,'held').round(4).to_string(index=False))
if __name__=='__main__':screen()
