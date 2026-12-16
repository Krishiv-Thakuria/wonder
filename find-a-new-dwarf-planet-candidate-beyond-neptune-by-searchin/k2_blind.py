"""Screen the full area and lock a ranked list without using the next time sample."""
from k2_search import *
from k2_predict import positions,cols
from scipy.ndimage import maximum_filter
from sky import elements
def scan(n,npc,gap=1.5):
    out=base/f'blind-{n}-{npc}'
    out.mkdir(exist_ok=True)
    assert not (out/'models.csv').exists()
    candidates=files(n)
    assert len(candidates)>=int(.86*n)
    f=Field(paths=candidates)
    grid=bank(f,gap)
    print('trial',n,npc,len(grid),'times',len(f.t),np.ptp(f.t),flush=True)
    pd.DataFrame(dict(tdb=f.t)).to_csv(out/'times.csv',index=False)
    p,q,diag=process(f.a,npc)
    diag.to_csv(out/'diag.csv',index=False)
    print('median tile',diag.median().round(3).to_dict(),flush=True)
    for reverse in [False,True]:
        if stop():return
        st=time.monotonic()
        b,w=search(f,p,q,grid,reverse=reverse)
        a=peaks(b,w,grid,5.5)
        a.to_csv(out/('reverse.csv' if reverse else 'peaks.csv'),index=False)
        print('reverse',reverse,'time',round(time.monotonic()-st,2),'peaks',len(a),[(v,int(sum(a.score>v))) for v in (6.,6.5,7.,7.5,8.)],flush=True)
        if reverse or not len(a):continue
        xy=a[['x','y']].to_numpy()
        track,s=f.tracks(xy,*grid[a.key.to_numpy()].T)
        score,count,signals,wgt=sample(p,q,track)
        models=pd.DataFrame(s,columns=cols)
        models['epoch']=f.epoch-grid[a.key.to_numpy(),0]/C
        models['ra'],models['dec']=f.ref.all_pix2world(xy+[f.x,f.y],0).T
        models['trial']=np.arange(1,len(a)+1)
        models['discovery_score']=a.score
        models['anchor_x']=a.x+f.x
        models['anchor_y']=a.y+f.y
        models['check']=score
        models['valid']=count
        models['positive']=np.sum((signals>.45)&(wgt>.01),axis=0)
        models['q']=[elements(k)['q'] for k in s]
        models['inc']=[elements(k)['inc'] for k in s]
        print(models.nlargest(6,'check')[['trial','anchor_x','anchor_y','ra','dec','discovery_score','check','valid','positive','q','inc']].round(3).to_string(index=False),flush=True)
        models.to_csv(out/'models.csv',index=False)
        np.savez_compressed(out/'values.npz',signals=signals,wgt=wgt)
if __name__=='__main__':scan(*map(int,sys.argv[1:]))
