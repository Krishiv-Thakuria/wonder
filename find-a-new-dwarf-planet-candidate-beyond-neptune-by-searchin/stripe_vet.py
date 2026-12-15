"""Vet emerging Sloan pairs using a later survey and calculated asteroid positions."""
from stripe_check import *
from sky import norm,vec,AS


def run(minutes,limit):
    deadline=time.monotonic()+minutes*60
    visited=set()
    while True:
        for file in sorted(out.glob('???/pairs.csv')):
            w=file.parent
            if not (w/'stats.json').exists() or int(w.name)<7:continue
            q=pd.read_csv(w/'sources.csv')
            a=pd.read_csv(file)
            use=set()
            for _,r in a.iterrows():
                if r.H<6.6 and r.sep>205:use.update([r['first'],r['last']])
            for _,u in q[q.id.isin(use)].iterrows():
                if (ROOT/'halt').exists() or (folder/'stop').exists() or len(visited)>=limit:return
                if u.id in visited or (w/(u.id+'-checks.json')).exists():continue
                visited.add(u.id)
                print('tile',w.name,u.id,flush=True)
                result=dict(id=u.id,mjd=u.mjd,ra=u.ra,dec=u.dec)
                try:
                    a=mast(u,w)
                    sep=AS*norm(vec(a.raStack.astype(float),a.decStack.astype(float))-vec(u.ra,u.dec)) if len(a) else np.array([])
                    result.update(nstack=len(a),closest=min(sep) if len(a) else None)
                    if len(a) and min(sep)<.7:
                        result['rPSFMag']=float(a.iloc[sep.argmin()].rPSFMag)
                    else:
                        text=lookup(u,w,'645')
                        hits=[]
                        for line in text.splitlines():
                            if line.startswith('#') or '|' not in line:continue
                            v=[c.strip() for c in line.split('|')]
                            if len(v)<12:continue
                            hits.append(dict(name=v[1],number=v[0],kind=v[4],V=float(v[5]),err=float(v[6]),offset=float(v[7]),distance=float(v[11])))
                        result['skybot']=hits
                    (w/(u.id+'-checks.json')).write_text(json.dumps(result))
                    print(result,flush=True)
                except (ValueError,requests.RequestException,TypeError,KeyError) as exc:
                    print('problem',str(exc)[:95],flush=True)
                    if getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(20)
        if time.monotonic()>=deadline:break
        time.sleep(50)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    p.add_argument('--limit',type=int,default=90)
    a=p.parse_args()
    run(a.minutes,a.limit)
