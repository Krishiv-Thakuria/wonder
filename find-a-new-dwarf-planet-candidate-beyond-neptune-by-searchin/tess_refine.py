"""Test whether separate fifths of a TESS sector support a consistent trajectory."""
from tess_blind import *
from tess_site import trajectory
from pathlib import Path

saved=Path('measurements')


def refine(t,h,v,path):
    # Global ranking already used all frames. This is a consistency check.
    # For each section fit the start and end only to the other four fifths.
    delta=np.indices((5,)*4).reshape(4,-1).T*.5-1.
    frac=(t-t[0])/(t[-1]-t[0])
    add=delta[None,:,:2]+frac[:,None,None]*(delta[None,:,2:]-delta[None,:,:2])
    trial=path[:,None,:]+add
    f,w=estimate(h,v,trial)
    ix=np.arange(len(t))
    sky=(trial[:,:,0]>=2)&(trial[:,:,0]<h.shape[2]-3)&(trial[:,:,1]>=2)&(trial[:,:,1]<h.shape[1]-3)
    f=f*sky
    w=w*sky
    def choose(use):
        merit=score(f[use],w[use])
        valid=sky[use].mean(axis=0)>=.75
        return np.argmax(np.where(valid,merit,-np.inf)) if valid.any() else len(delta)//2
    leave=np.empty_like(path)
    for part in np.array_split(ix,5):
        j=choose(~np.isin(ix,part))
        leave[part]=trial[part,j]
    j=choose(ix)
    best=trial[:,j]
    z=measure(t,h,v,leave)
    p=measure(t,h,v,best)
    return dict(selected=p['total'],out=z['total'],support=z['fraction'],weakest=min(z['seg'+str(j)] for j in range(5)),
                positive=sum(z['seg'+str(j)]>0 for j in range(5)),drop=min(z['omit'+str(j)] for j in range(5)),
                scatter=np.sqrt(np.mean(norm(leave-best)**2)),**dict(zip(['dx1','dy1','dx2','dy2'],delta[j]))),best


def run(name):
    key=name.replace(' ','')
    t,h,v,n,w,sha=product(name)
    location=trajectory(name)
    xy,r,paths=tracks(t,w,h.shape[1:],1.,location)
    peaks=pd.read_csv(saved/f'tess-{key}-scan.csv')
    assert set(peaks.sha)=={sha}
    result=[]
    tested=[]
    for z in peaks.itertuples():
        if paused():return
        assert np.allclose(xy[z.index]*z.direction,[z.dx,z.dy])
        path=paths[z.index]*z.direction+[z.x,z.y]
        try:q,best=refine(t,h,v,path)
        except ValueError as e:
            if 'translated sky' not in str(e):raise
            continue
        tested.append(best)
        result.append(dict(direction=z.direction,rank=z.rank,x=z.x,y=z.y,index=z.index,original=z.score,**q))
    d=pd.DataFrame(result)
    pred=w.all_world2pix(np.column_stack(lonlat(geocentric(name,t)-location(t))),0)
    d['error']=np.sqrt(np.mean(norm(np.stack(tested)-pred)**2,axis=1))
    d.to_csv(saved/f'tess-{key}-refined.csv',index=False)


def report(name):
    key=name.replace(' ','')
    d=pd.read_csv(saved/f'tess-{key}-refined.csv')
    a=pd.read_csv(saved/f'tess-{key}-scan.csv')
    assert not d.duplicated(['direction','rank']).any()
    assert len(d.merge(a,on=['direction','rank','x','y','index']))==len(d)
    print(name,'tested',len(d),'of',len(a),'positive in all sections',d[d.positive==5].groupby('direction').size().to_dict())
    show=['direction','rank','original','selected','out','weakest','positive','drop','scatter','error']
    print(pd.concat([d.sort_values('drop',ascending=False).groupby('direction').head(4),d.nsmallest(1,'error')]).drop_duplicates()[show].round(3).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+',choices=list(cases))
    p.add_argument('--pixels',action='store_true')
    a=p.parse_args()
    for name in a.names:
        if a.pixels:run(name)
        report(name)
