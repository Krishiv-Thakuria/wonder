"""Measure loss of single moving sources through the complete pixel reduction."""
from tess_sensitivity import *
from contextlib import redirect_stdout


def segment(dt,h,v,path):
    y,x=np.mgrid[-55:56,-55:56]
    o=np.c_[x.ravel(),y.ravel()]
    use=(np.hypot(*o.T)>3.)
    for j,n in enumerate(h.shape[::-1][:2]):
        lo,hi=np.percentile(path[:,j],[5,95])
        use&=(o[:,j]+lo>=2)&(o[:,j]+hi<n-2)
    shift=np.vstack([[0.,0.],o[use]])
    f,w=estimate(h,v,path[:,None,:]+shift)
    good=(w.sum(axis=0)>.45*np.median(w.sum(axis=0)))
    good[0]=False
    raw=score(f,w)
    total=calibrated(raw,good)[0]
    parts=[calibrated(score(f[q],w[q]),good)[0] for q in np.array_split(np.arange(len(dt)),5)]
    return dict(score=total,positive=int(sum(x>0 for x in parts)),flux_est=f[:,0].sum()/w[:,0].sum(),controls=int(good.sum()))


def one(name,t,im,w,path,shifts,levels,tag):
    y,x=np.indices(im.shape[1:])
    sig=.76
    rows=[]
    out=base/(tag+'-single.csv')
    if out.exists():rows=pd.read_csv(out).to_dict('records')
    finished={(int(r['dx']),int(r['dy']),float(r['flux'])) for r in rows}
    for a,b in shifts:
        px=np.exp(-.5*((x[0]-path[:,0,None]-a)/sig)**2)
        py=np.exp(-.5*((y[:,0]-path[:,1,None]-b)/sig)**2)
        model=(py[:,:,None]*px[:,None,:]/(2*np.pi*sig**2)).astype('f4')
        for flux in levels:
            if paused():return
            if (a,b,flux) in finished:continue
            with redirect_stdout(io.StringIO()):
                tt,arr,wt,ref=clean(t,im+flux*model)
            dt,h,v,n=bins(tt,*smooth(arr,wt))
            p=np.column_stack([np.interp(dt,t,z) for z in path.T])+[a,b]
            item=segment(dt,h,v,p)
            rows.append(dict(name=name,dx=a,dy=b,flux=flux,**item))
            print(tag,a,b,flux,round(item['score'],3),item['positive'],flush=True)
            pd.DataFrame(rows).to_csv(out,index=False)
    d=pd.DataFrame(rows)
    d['hit']=(d.score>7)&(d.positive>=4)
    print(d.groupby('flux').agg(n=('hit','size'),passes=('hit','sum'),median=('score','median')).round(3).to_string(),flush=True)


def run(name):
    tag=name.replace(' ','')
    t,im,w,sha=source(name)
    xy=project(t,w,name)
    a=pd.read_csv(base/(tag+'-added.csv'))
    shifts=a[['dx','dy']].drop_duplicates().values
    one(name,t,im,w,xy,shifts,[0.,.12,.20,.30,.40],tag)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    run(p.parse_args().name)
