"""Check individual PS1 visits for a fixed source at either isolated early date."""
from four_to128_check import *
from pan_positions import detections
def check(freeze=False):
    a=select(pd.read_csv(dest/'TO128-field.csv.gz'))
    w=dest/'TO128-pan.csv'
    if freeze:
        chunks=[]
        for t in a[a.mid<57400].itertuples():
            if chunks:time.sleep(22)
            d=detections(t.ra,t.dec,.0025 if t.expnum==300935 else .008,flux=None)
            d['expnum']=t.expnum
            chunks.append(d)
        pd.concat(chunks,ignore_index=True).to_csv(w,index=False)
    b=pd.read_csv(w)
    reject=[]
    for r in a[a.mid<57400].itertuples():
        u=b[b.expnum==r.expnum].copy()
        u['sep']=AS*norm(vec(r.ra,r.dec)-vec(u.ra,u.dec))
        x=u[(u.psfQfPerfect>.83)&(u.psfFlux>0)&(u.sep<.38)]
        print('DECam',r.expnum,'PS1',len(u),'near',u.sep.min(),'good',len(x),'nights',x.obsTime.astype(int).nunique(),'span',x.obsTime.max()-x.obsTime.min(),flush=True)
        if x.obsTime.astype(int).nunique()>=4 and np.ptp(x.obsTime)>365:reject.append(r.expnum)
    return reject
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    check(p.parse_args().freeze)
