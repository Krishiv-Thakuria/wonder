"""Check for missing entries by a sky search rather than the original object key."""
from pan_clock_field import *
from pan_positions import detections,vec,norm,AS
def nearby():
    d=replay()
    p=base/'ps-fields-cones.csv'
    data=[]
    for r in d[d.returned!=d.nDetections].itertuples():
        path=work/f'{r.tile:03d}'/'positions.csv'
        row=pd.read_csv(path).set_index('objID').loc[r.objID]
        try:
            a=detections(row.ra,row.dec,.0015,flux=None)
            a['sep']=AS*norm(vec(a.ra,a.dec)-vec(row.ra,row.dec))
            a['dt']=abs(a.obsTime-r.mjd)
            a['parent']=r.objID
            a['src_ra']=row.ra
            a['src_dec']=row.dec
            print('cone',r.objID,len(a),'same',sum(a.objID==r.objID),'at visit',sum((a.dt<.2)&(a.sep<1.5)),flush=True)
            data.append(a[['parent','src_ra','src_dec','objID','detectID','imageID','obsTime','ra','dec','dt','sep']])
            pd.concat(data,ignore_index=True).to_csv(p,index=False)
        except Exception as e:
            print(type(e).__name__,str(e)[:115],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(18)
def verify():
    z=replay()
    q=z[z.nDetections==z.returned]
    print('complete entries only')
    print(pd.crosstab(q.minimum>.2,q.dt>.022))
    x=z[z.nDetections!=z.returned]
    d=pd.read_csv(base/'ps-fields-cones.csv')
    assert set(x.objID)==set(d.parent)
    sep=AS*norm(vec(d.ra,d.dec)-vec(d.src_ra,d.src_dec))
    np.testing.assert_allclose(sep,d.sep,atol=.0001)
    np.testing.assert_allclose(abs(d.obsTime-d.parent.map(x.set_index('objID').mjd)),d.dt,atol=.000001)
    for r in x.itertuples():
        u=d[d.parent==r.objID]
        close=u[(u.dt<.20)&(u.sep<1.5)]
        print(r.objID,'nearby',len(u),'same ID',sum(u.objID==r.objID),'close in space and time',len(close))
    print('total in five local cones',len(d))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    if p.parse_args().live:nearby()
    verify()
