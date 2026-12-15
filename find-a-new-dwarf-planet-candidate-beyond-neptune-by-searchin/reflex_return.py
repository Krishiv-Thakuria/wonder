"""Follow the fastest significant Rubin arcs whose reflex distances imply bright H."""
from rubin_rate import *
from rubin_patch import request
from daily_next import root as latest
import json
out=base/'roll'
def sample():
    x,z,d=survey(130,look=False)
    cat=Catalog(latest)
    p=z[(z.Hproxy<5.8)&(z.template<.75)].nlargest(28,'signif').copy()
    p[['near','prior']]=[cat.near(u.mjd,u.code,u.ra,u.dec,1)[0] for u in p.itertuples()]
    return p.reset_index(drop=True),d
def sql(r):
    # Use a cone around the discovery group. Keep assigned neighbors
    # to detect coincidences and reduce the threshold for fainter bands.
    return request(r,1.32).replace('l.psfflux>620','l.psfflux>395')
def gather(r):
    a=fetch(sql(r)).drop_duplicates('measurement_id').copy()
    a=a[(~a.isnegative)&(~a.isdipole)&a.ra.notna()&a.dec.notna()].copy()
    if len(a):
        a['utc']=Time(a.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
        a['mag']=31.4-2.5*np.log10(a.psfflux)
        a['V']=a.mag+a.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return a.sort_values('utc').reset_index(drop=True) if len(a) else a
def run():
    out.mkdir(exist_ok=True)
    p,d=sample()
    p.to_csv(out/'groups.csv',index=False)
    p=p[(p.prior>20)|(p.index==0)]
    errors=0
    for i,r in p.iterrows():
        flag=out/(str(i)+'.json')
        if flag.exists():continue
        if (ROOT/'halt').exists() or (out/'stop').exists() or (base/'stop').exists():return
        if sum(f.stat().st_size for f in base.rglob('*') if f.is_file())>680e6:return
        try:
            print('query',i,r['name'],r.ra,r.dec,flush=True)
            a=gather(r)
            if not len(a):continue
            result=dict(index=i,rows=len(a),measured=int(sum(a.oid==int(r['name']))),dates=a.utc.astype(int).nunique(),assigned=int(sum(a.ssobjectid.fillna(0)!=0)))
            print(result,flush=True)
            flag.write_text(json.dumps(result,default=int))
            errors=0
            time.sleep(125)
        except (ValueError,requests.RequestException) as e:
            errors+=1
            print('issue',type(e).__name__,str(e)[:120],flush=True)
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(175)
if __name__=='__main__':run()
