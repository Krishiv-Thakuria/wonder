"""Resolve persistent stars at crowded-sky inputs through PS1 individual visits."""
from four_decam_plane import *
from pan_positions import detections
def work(k):
    w,d,r=inputs(k)
    out=[]
    for t in d.itertuples():
        if (ROOT/'halt').exists() or (mosaic/'stop').exists():return
        b=detections(t.ra,t.dec,.0019,flux=None)
        b['sep']=AS*norm(vec(t.ra,t.dec)-vec(b.ra,b.dec))
        b['id']=t.id
        h=b[(b.sep<.35)&(b.psfQfPerfect>.83)&(b.psfFlux>0)]
        print(k,t.id,'near',round(b.sep.min(),3),'detections',len(h),'days',round(np.ptp(h.obsTime),1) if len(h) else 0,flush=True)
        out.append(b[b.sep<1.5].copy())
        pd.concat(out,ignore_index=True).to_csv(w/f'ps1-{k}.csv',index=False)
        time.sleep(21)
if __name__=='__main__':
    for k in targets[1::2]:work(k)
