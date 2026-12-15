"""Look for alternative catalog identifications in the strongest Rubin motions."""
from reflex_return import *
from season_identify import lookup
from rubin_prior import sources
def run():
    a=pd.read_csv(out/'groups.csv',dtype={'name':str})
    _,_,d=survey(130,look=False)
    w,e=sources()
    a['id']='roll-'+a.name
    m=[]
    for r in a.itertuples():
        v=d[d.oid==int(r.name)]
        known=e[e.diaSourceId.isin(v.measurement_id)].designation.unique()
        z=dict(name=r.name,index=r.Index,existing=' '.join(known),prior=r.prior)
        path=out/(r.id+'.txt')
        if (ROOT/'halt').exists() or (out/'stop').exists():return
        cached=path.exists()
        if not len(known) and r.prior>10:
            try:
                response=lookup(r,out,'X05')
                near=[]
                for line in response.splitlines():
                    if line.startswith('#') or line.count('|')<9:continue
                    fields=[i.strip() for i in line.split('|')]
                    try:
                        gap,vx,vy=map(float,fields[7:10])
                        near.append((gap,fields[1],vx,vy,float(fields[5])))
                    except ValueError:continue
                if near:
                    gap,obj,vx,vy,mag=min(near)
                    z.update(object=obj,distance=gap,dx=vx-r.vx,dy=vy-r.vy,V=mag)
                print(r.Index,near[:2] if near else response[:29].strip(),flush=True)
            except (requests.RequestException,ValueError) as exc:
                print(type(exc).__name__,str(exc)[:80],flush=True)
                if getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(50)
            if not cached:time.sleep(37)
        m.append(z)
        pd.DataFrame(m).to_csv(out/'prior.csv',index=False)
if __name__=='__main__':run()
