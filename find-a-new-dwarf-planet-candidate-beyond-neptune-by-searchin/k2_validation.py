"""Second sky patch. Require the detected path to follow each injection over time."""
from k2_search import *
packet=Path('measurements/k2-test')
patch=np.s_[625:1009,626:1010]
def freeze():
    packet.mkdir(exist_ok=True)
    rows=[]
    for f in files(11):
        with np.load(f,allow_pickle=False) as d:
            a={k:d[k] for k in d.files}
        a['encoded']=a['encoded'][patch]
        a['origin']=[patch[0].start,patch[1].start]
        rows.append(dict(index=int(a['index']),frame=str(a['filename']),digest=str(a['sha256']),
                         bjd=float(a['bjd']),tdb=float(a['tdb']),quality=int(a['quality'])))
        np.savez_compressed(packet/f.name,**a)
    assert len(rows)==11
    pd.DataFrame(rows).to_csv(packet/'manifest.csv',index=False)
    d=pd.read_csv(base/'kepler.csv')
    d.to_csv(packet/'kepler.csv',index=False)

def replay(save=False):
    d=pd.read_csv(packet/'kepler.csv')
    curve=CubicSpline(d.tdb.to_numpy(),d[['x','y','z']].to_numpy(),extrapolate=False)
    paths=[packet/f'{k}.npz' for k in pd.read_csv(packet/'manifest.csv')['index']]
    f=Field(rect=patch,paths=paths,curve=curve)
    grid=bank(f)
    print(len(f.t),'visits, days',round(np.ptp(f.t),5),'directions and speeds',len(grid))
    xy,flux,rho,states=f.plants(15,16,seed=2193)
    ref=xy[f.id]
    rows=[]
    for label,cube in [('science',f.a),('injected',f.inject(xy,flux))]:
        p,q,stats=process(cube,5)
        for reverse in ([False,True] if label=='science' else [False]):
            b,w=search(f,p,q,grid,reverse=reverse)
            a=peaks(b,w,grid,6.)
            print(label,'reverse',reverse,'peaks',len(a),'max',round(float(b.max()),3),flush=True)
            a['label']='reverse' if reverse else label
            rows.append(a)
            if label=='injected':
                table=pd.DataFrame(dict(x=ref[:,0],y=ref[:,1],flux=flux,distance=rho))
                table['path_rms']=np.inf
                table['score']=np.nan
                if len(a):
                    coords=a[['x','y']].to_numpy()
                    tracks,_=f.tracks(coords,*grid[a.key.to_numpy()].T)
                    pairs=cKDTree(coords).query_ball_point(ref,1.65)
                    for j,ids in enumerate(pairs):
                        if not len(ids):continue
                        diff=tracks[:,ids]-xy[:,j,None]
                        rms=np.sqrt(np.mean(norm(diff)**2,axis=0))
                        k=int(np.argmin(rms))
                        table.loc[j,'path_rms']=rms[k]
                        table.loc[j,'score']=a.score.iat[ids[k]]
                table['hit']=table.path_rms<1.45
                print(table.groupby('flux').hit.agg(['sum','size']).to_string())
    if save:
        pd.concat(rows).to_csv(packet/'peaks.csv',index=False)
        table.to_csv(packet/'recovery.csv',index=False)
    return table
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay('--freeze' in sys.argv)
