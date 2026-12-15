"""Query one measured position from each DAD track in the 70-day-gap links."""
from dad_foreground import lookup,read,ROOT,base,sample,np,pd,time,requests
from pathlib import Path


def run():
    w=base/'focus70'
    a=pd.read_csv(w/'accepted.csv.gz')
    m=pd.read_csv(w/'measured.csv.gz')
    ids=set(m[m.id.isin(' '.join(a.ids).split())&m.id.str.startswith('D')].name)
    x=pd.read_csv(base/'ranges.csv')
    d=sample()
    f=base/'foreground'
    f.mkdir(exist_ok=True)
    queries=[]
    matches=[]
    for key in sorted(ids):
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        r=x[x.movid==key].iloc[0]
        q=d[d.key==r.key]
        h=q.iloc[np.argmin(abs(q.mjd-r.mjd))].copy()
        old=sorted(f.glob('*-'+key+'.txt'))
        h['id']=old[0].stem if old else 'link-'+key
        try:
            text=lookup(h,f)
            found=read(text,r,h)
            print(key,[(i['object'],round(i['offset'],3),round(float(i['delta']),3)) for i in found],flush=True)
            queries.append(dict(movid=key,id=h.id,mjd=h.mjd,ra=h.ra,dec=h.dec,count=len(found)))
            for b in found:matches.append(dict(movid=key,**b))
            pd.DataFrame(queries).to_csv(w/'queries.csv',index=False)
            if matches:pd.DataFrame(matches).to_csv(w/'skybot.csv',index=False)
        except (requests.RequestException,ValueError) as err:
            print('unavailable',key,str(err)[:80],flush=True)
            if getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):return
        if not old:time.sleep(32)


if __name__=='__main__':run()
