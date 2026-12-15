"""Check stationary neighbors at the positions of each subarcsecond holdout."""
from decaps_verify import *
from pan_positions import detections
from requests import RequestException
def get(w):
    s=pd.read_csv(w/'orbits.csv')
    b=pd.read_csv(w/'positions.csv')
    todo=' '.join(s[s.hold<1.].sort_values('rms').ids).split()
    saved=w/'ps1'
    saved.mkdir(exist_ok=True)
    failed=0
    for key in dict.fromkeys(todo):
        if (ROOT/'halt').exists() or (strip/'stop').exists():break
        p=saved/f'{key}.csv.gz'
        if p.exists():continue
        v=b[b.id==key].iloc[0]
        try:
            a=detections(v.ra,v.dec,.0023,flux=None)
            a['id']=key
            a['sep']=AS*norm(vec(v.ra,v.dec)-vec(a.ra,a.dec))
            x=a[(a.sep<.36)&(a.psfFlux>0)&(a.psfQfPerfect>.83)]
            print(key,len(a),len(x),round(a.sep.min(),3),x.obsTime.astype(int).nunique(),round(x.obsTime.max()-x.obsTime.min(),2),flush=True)
            a.to_csv(p,index=False)
            failed=0
        except (RequestException,ValueError) as err:
            print('failure',str(err)[:65],flush=True)
            failed+=1
            if failed>=3 or getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(27+55*failed)
if __name__=='__main__':get(strip/'groups-11-16800')
