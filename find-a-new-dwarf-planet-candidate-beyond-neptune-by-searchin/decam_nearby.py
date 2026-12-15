"""Check the environment of the most interesting long-trail detections."""
from decam_bulge import *
from hsc_static import measure,retrieve,area as images
hot=[343,324,320,180,330,181,198,208,230,214,326]
def static(which):
    failures=0
    for j in which:
        if (ROOT/'halt').exists() or (folder/'halt').exists():break
        x=group([j])
        path=folder/f'stars-{j}.csv'
        if path.exists():continue
        r=SimpleNamespace(name=f'arc-{j}',ra=x.ra.mean(),dec=x.dec.mean())
        try:
            cached=(images/(r.name+'.fits')).exists()
            h,a=retrieve(r)
            rows=[]
            for y in x.itertuples():
                rows.append(measure(h,a,SimpleNamespace(ra=y.ra,dec=y.dec,name=y.id)))
            b=pd.DataFrame(rows)
            b.to_csv(path,index=False)
            print(j,b.round(3).to_string(index=False),flush=True)
            if not cached:time.sleep(55)
            failures=0
        except (ValueError,IndexError,KeyError,requests.RequestException) as exc:
            print(j,str(exc)[:100],flush=True)
            failures+=1
            if failures>2 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(91)
def around(which):
    m,b=load()
    ex=all_visits()
    cache={}
    for j in which:
        t=m.loc[j]
        d=group([j])
        if t.field not in cache:
            if t.field.startswith('anu-'):x=frame(int(t.field[-2:]),ex)
            else:x=collect([next(z for z in pointings() if z[0]==t.field)],ex)
            cache[t.field]=x
        x=cache[t.field]
        y=x[(abs(x.mjd-t.mjd)<1.1)&(AS*norm(vec(x.ra,x.dec)-vec(t.ra,t.dec))<125)].copy()
        dt=y.mjd.to_numpy()-t.mjd
        pos=AS*(vec(y.ra,y.dec)-vec(t.ra,t.dec))@basis(vec(t.ra,t.dec))[:2].T
        y['miss']=norm(pos-dt[:,None]*24*np.array([t.vx,t.vy]))
        y['dv']=y.V-t.V
        print('sequence',j,t.field,'near',len(y),'nights',sorted(set(x.mjd[(abs(x.mjd-t.mjd)<125)].astype(int))),flush=True)
        print(y.nsmallest(8,'miss')[['id','mjd','miss','V','dv','filter','err','flags','fwhm','seeing']].round(4).to_string(index=False),flush=True)
        y.to_csv(folder/f'around-{j}.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='*',type=int)
    p.add_argument('--images',action='store_true')
    args=p.parse_args()
    (static if args.images else around)(args.ids or hot)
