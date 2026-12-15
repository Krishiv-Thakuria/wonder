"""Check for persistent Galactic stars in DECaPS DR2 at the DECam inputs."""
from decaps_query import get,work
from four_warps import *
from stripe_deep import analyze
targets=['15850-005-2296','8950-016-152','15850-005-1556','8950-016-74']
def query(k):
    w,d,r=inputs(k)
    cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.002)'%(t.ra,t.dec) for t in d.itertuples()]
    sql='select obj_id,ra,dec,ndet,ndet_ok,epochmean,epochrange,posstdev,mean_mag_g,mean_mag_r,mean_mag_i,mean_mag_z,nmag_g,nmag_r,nmag_i,nmag_z from decaps_dr2.object where ('+' or '.join(cones)+')'
    b=get(sql)
    print('DECaPS',k,len(b),flush=True)
    if not len(b):return
    data=[]
    for t in d.itertuples():
        z=b.copy()
        z['gap']=AS*norm(vec(t.ra,t.dec)-vec(z.ra,z.dec))
        z=z[z.gap<7.].sort_values('gap')
        z['id']=t.id
        data.append(z)
        h=z[z.epochrange>1.].head(2)
        print(t.id,len(z),'persistent',h[['gap','ndet','epochrange','mean_mag_r','mean_mag_z']].round(3).values.tolist(),flush=True)
    result=pd.concat(data)
    result.to_csv(w/f'plane-{k}.csv',index=False)
    return result
def images(k):
    w,d,r=inputs(k)
    path=w/f'stack-{k}.csv'
    results=[]
    for t in d.itertuples():
        if (ROOT/'halt').exists() or (mosaic/'stop').exists():return
        try:
            b=analyze(t,'decaps2')
            if len(b):
                print(k,t.id,b.sn.round(3).tolist(),b.peak.round(3).tolist(),flush=True)
                results.append(b)
                pd.concat(results,ignore_index=True).to_csv(path,index=False)
        except Exception as err:
            print('problem',t.id,str(err)[:120],flush=True)
            if any(str(v) in str(err)[:9] for v in (401,403,429)):raise
        time.sleep(16)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--images',action='store_true')
    p.add_argument('keys',nargs='*')
    a=p.parse_args()
    for k in a.keys or targets:
        if (ROOT/'halt').exists():break
        if a.images:images(k)
        else:
            query(k)
            time.sleep(51)
