"""Recover the original measurements for adjacent-night hypotheses and fit all positions."""
from decam_colorcurve import *
import decam_triangle as tri
from sky import tdb
from season_fifth import refine,negative,predict
def get_data(p,q,y):
    ids=set(q['second'])|set(q.third)|set(q['first'])
    a=y[y.id.isin(ids)].copy()
    if not len(a) or len(a)!=len(ids):return
    if len(a)>156:raise ValueError('split ID batch')
    return measure(a,p)
def fit(q,r,m):
    t0=tdb(r.mjd)
    rows=[]
    for row in q.itertuples():
        d=m[m.objectid.isin([row.first,row.second,row.third])]
        if d.objectid.nunique()!=3:continue
        # Fit the angular velocity and distance at the observed group center.
        groups=[]
        for name,x in d.groupby('objectid'):
            ra,dec=lonlat(vec(x.ra,x.dec).mean(axis=0))
            groups.append(dict(id=name,mjd=x.mjd.mean(),ra=ra,dec=dec,V=x.V.median()))
        x=pd.DataFrame(groups)
        d2=x[x.id!=r.id].reset_index(drop=True)
        a=r.copy()
        a['refx'],a['refy']=a.dx,a.dy
        a['rmin']=28.
        a['rmax']=800.
        a['rms']=max(.17,a.err*a.lever)
        init=tri.initial(a,d2)
        if init is None:continue
        s=init[2]
        dt=tdb(d.mjd.to_numpy())-t0
        obs=observer(d.mjd.to_numpy(),'W84')
        v=vec(d.ra,d.dec)
        states,rms=refine(s.copy(),dt[None],obs[None],v[None])
        if rms[0]>.45:continue
        st=states[0]
        z=predict(st[None],dt,obs)[0][0]
        off=AS*norm(z-v)
        loss=np.sum((off/d.sig)**2)
        el=elements(st)
        rows.append(dict(ids=' '.join([row.first,row.second,row.third]),n=len(d),rms=rms[0],err=max(off),chi=loss,
                      p=chi2.sf(loss,2*len(d)-6),epoch=t0,H=d.V.median()-10*np.log10(el['r']),**el,**dict(zip(cols,st))))
    return pd.DataFrame(rows)
def runtri(days,duration):
    z=pd.read_csv(work/'strong.csv').set_index('id',drop=False)
    folder=work/'arc'
    ex=all_visits()
    end=time.monotonic()+duration*60
    while True:
        run(days)
        for f in sorted(folder.glob(f'*-{days}.arcs.csv')):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            p=f.parent/f.name.split('.')[0]
            p.mkdir(exist_ok=True)
            if (p/'summary.json').exists():continue
            q=pd.read_csv(f)
            if not len(q):continue
            trial=q.sort_values(['H','error']).head(76)
            r=z.loc[f.name.split('-')[0]]
            live=not (p/'measure.csv.gz').exists()
            raw=get_data(p,trial,pd.read_csv(folder/(p.name+'.csv.gz')))
            if raw is None:return
            a=timed(raw,ex)
            y=fit(trial,r,a)
            print('anchor',r.id,len(q),'trials',len(trial),'positions',len(a),'refined',len(y),flush=True)
            if len(y):
                print(y.sort_values('H').head(6)[['ids','n','rms','p','H','q','inc','r']].round(3).to_string(index=False),flush=True)
                y.to_csv(p/'solutions.csv',index=False)
            (p/'summary.json').write_text(json.dumps(dict(all=len(q),trials=len(trial),n=len(a),refined=len(y))))
            if live:time.sleep(105)
        if time.monotonic()>end:return
        time.sleep(58)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--days',type=int,default=17)
    ap.add_argument('--minutes',type=int,default=0)
    a=ap.parse_args()
    runtri(a.days,a.minutes)
