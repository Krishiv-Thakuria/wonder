"""Screen four nights in the NSC with short-duration centroids including merged pairs."""
from quad_track import *
short=root/'short'
def patches():
    yield 315.045,-17.890,.22
    yield 315.,-18.795,.60
    for theta in np.arange(8)*np.pi/4:
        yield 315.+.77*np.cos(theta),-18.795+.725*np.sin(theta),.475
def sql(i):
    x,y,r=list(patches())[i]
    q=f"""select id,ra,dec,mjd,raerr,decerr,ndet,nphot,deltamjd,rmag,rerr,asemi,bsemi,fwhm,class_star,flags
    from nsc_dr2.object where q3c_radial_query(ra,dec,{x:.6f},{y:.6f},{r:.6f})
    and mjd between 56398 and 56402 and deltamjd<0.23 and nphot>=1 and flags<=3
    and rmag between 15.5 and 23.8 and rerr between 0.001 and 0.26"""
    return ' '.join(q.split())
def getobj(i):
    target=short/f'{i:03d}.csv.gz'
    if not target.exists():
        raw=nsc(sql(i))
        if not raw.startswith(b'id,ra,dec,') or not raw.endswith(b'\n') or b'ERROR' in raw or raw.count(b'\n')>300000:
            raise ValueError(raw[:135])
        write(target,raw)
    return pd.read_csv(target)
def reduce(d):
    d=d.drop_duplicates('id').copy()
    d['V']=d.rmag+.31
    d['mjd']=d.mjd+30./86400
    return d[(d.bsemi>.35*d.asemi)&d.fwhm.between(.44,3.2)].sort_values(['mjd','id']).reset_index(drop=True)
def collect(first,last):
    short.mkdir(exist_ok=True,parents=True)
    err=0
    for i in range(first,min(last,len(list(patches())))):
        if (ROOT/'halt').exists() or (short/'stop').exists():return
        flag=short/f'{i:03d}.json'
        if flag.exists():continue
        print('cone',i,list(patches())[i],flush=True)
        try:
            a=getobj(i)
            d=reduce(a)
            info=dict(tile=i,total=len(a),kept=len(d),counts=d.mjd.astype(int).value_counts().to_dict())
            print(info,flush=True)
            flag.write_text(json.dumps(info))
            err=0
        except Exception as e:
            err+=1
            print(type(e).__name__,str(e)[:100],flush=True)
            if err>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(50+150*err)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=10)
    a=p.parse_args()
    collect(a.start,a.stop)
