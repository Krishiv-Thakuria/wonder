"""Direct four-season search including noisier color groups and different bracketing patterns."""
from decam_chromatic import *
import four_years as years
from ztf_years_inner import near
from season_fifth import negative
from sky import elements
from scipy.stats import chi2
def direct(x,i,libs,region=None,dest=work):
    r=plan().loc[i] if region is None else region
    center=(r.ra,r.dec)
    w=dest/f'{i:03d}'
    x=x.copy()
    x['year']=years.seasons(x.mjd,center[0])
    d=x[x.broad].reset_index(drop=True)
    if len(d)>4700:raise ValueError('split by pointing')
    allcounts=[]
    states=[]
    for lower,fn in libs:
        n,h=years.scan(fn,d,center,w/'four.part',lower)
        print('four',i,lower,len(d),n.tolist(),flush=True)
        a=years.fitall(d,h,center,station='W84',minimum=lower-1) if len(h) else h
        allcounts.append(dict(low=lower,counts=n.tolist(),refined=len(a)))
        if not len(a):continue
        a['ids']=[' '.join(u) for u in d.id.to_numpy()[a[years.keys].to_numpy(int)]]
        states.append(a)
    rows=[]
    if states:
        a=pd.concat(states,ignore_index=True).drop_duplicates('ids')
        for _,p in a.iterrows():
            y=x[x.id.isin(p.ids.split())]
            g=Fit(y.mjd,'W84',y.ra,y.dec,.18,epoch=p.epoch,limits=(55300.,59200.)).solve(p[cols].to_numpy(float))
            e=elements(g.state)
            t,ix=np.unique(x.mjd,return_inverse=True)
            z=g.predict(t,'W84')[0][ix]
            delta=AS*norm(vec(*z.T)-vec(x.ra,x.dec))
            q=x[(delta<1.65)&~x.night.isin(y.night)]
            H=y.V.median()-5*np.log10(e['r']*(e['r']-1))
            row=dict(ids=p.ids,epoch=g.epoch,**dict(zip(cols,g.state)),rms=g.rms,chi=g.chi2,p=chi2.sf(g.chi2,2),H=H,extra=' '.join(q.id),**e)
            print('path',p.ids,np.round([g.rms,e['r'],H],3),'extra',len(q),flush=True)
            rows.append(row)
        pd.DataFrame(rows).to_csv(w/'four.csv',index=False)
    (w/'four.json').write_text(json.dumps(dict(field=i,n=len(d),stats=allcounts,paths=len(rows))))
def run(minutes):
    out=work/'direct'
    libs=[(34,near(out)),(54,years.build(out))]
    end=time.monotonic()+minutes*60
    while True:
        for w in sorted(work.glob('???/positions.csv.gz')):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if (w.parent/'four.json').exists():continue
            direct(pd.read_csv(w),int(w.parent.name),libs)
        if time.monotonic()>end:return
        time.sleep(76)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
