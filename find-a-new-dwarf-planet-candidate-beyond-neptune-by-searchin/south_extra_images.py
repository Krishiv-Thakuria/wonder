"""Target individual unused COSMOS exposures, then repeat with artificial objects."""
from south_report import name,np,pd,cols,AS,vec,norm
from south_chunks import folder,ROOT,exposures
from south_images import request,frames,score,recover
from crowded_confirmation import filters
from orbit import Fit
import argparse,time

out=folder/'images'


def tests():
    s=pd.read_csv(name('trials'))
    d=pd.read_csv(name('positions'))
    c=pd.read_csv(name('stack'))
    ex=exposures()
    e=ex[AS*norm(vec(ex.ra,ex.dec)-vec(150.,2.))<5*3600].copy()
    e['mid']=e.mjd+e.exptime/172800.
    for k in sorted(c.case.unique()):
        row=s[s.case==k].iloc[0]
        x=d[d.case==k].sort_values('mjd')
        f=Fit(x.mjd.values,'W84',x.ra.values,x.dec.values,.2,epoch=row.epoch,
              limits=(53000,62500)).solve(row[cols].to_numpy(dtype=float))
        a=e[np.min(abs(e.mid.values[:,None]-x.mjd.values),axis=1)>.65].copy()
        p,cov,_=f.predict(a.mid.values,'W84')
        a['sep']=AS*norm(vec(*p.T)-vec(a.ra,a.dec))/3600
        a['ra'],a['dec']=p.T
        a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        a['expected']=x.V.median()-a['filter'].map(filters)
        a['margin']=a.depth95-a.expected
        a=a[(a.sep<.94)&(a.sigma<.55)&a['filter'].isin(['i','g','r','z'])].copy()
        a['priority']=a.expnum.map({637212:4,730388:3,637197:2}).fillna(0)
        a=a.sort_values(['priority','margin','sep'],ascending=[False,False,True])
        yield k,x,f,a.assign(day=a.mid.astype(int)).drop_duplicates('day')


def run(limit):
    out.mkdir(exist_ok=True)
    (out/'support').mkdir(exist_ok=True)
    data=list(tests())
    for k,x,f,a in data:
        tag='edge-'+k
        a.to_csv(out/'support'/(tag+'-pred.csv'),index=False)
        print(k,'options',len(a),'exp',a.expnum.tolist()[:4],flush=True)
    for j in range(limit):
        for k,x,f,a in data:
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            if j>=len(a):continue
            tag='edge-'+k
            r=a.iloc[j]
            path=out/(tag+'-legacy.csv')
            t=pd.read_csv(path) if path.exists() else pd.DataFrame()
            if len(t) and (r.expnum in t.exp.to_list() or len(t)>=2):continue
            try:
                p=request('season-'+tag+'-'+str(r.expnum),r.ra,r.dec,size=144)
                g=next(v for v in frames(p) if v[0]['expnum']==r.expnum)
                result=score(g,[r.ra,r.dec])
                if result is None:continue
                z=pd.DataFrame([dict(target=True,expected=r.expected,pred_exp=r.expnum,sigma=r.sigma,**result)])
                pd.concat([t,z],ignore_index=True).to_csv(path,index=False)
                print('test',k,r.expnum,r.mid,r.expected,r.sigma,result['sn'],flush=True)
                recover(tag,folder=out,fitted=(f,x))
            except Exception as e:print('unavailable',k,r.expnum,type(e).__name__,str(e)[:75],flush=True)
            time.sleep(8)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=3)
    run(p.parse_args().limit)
