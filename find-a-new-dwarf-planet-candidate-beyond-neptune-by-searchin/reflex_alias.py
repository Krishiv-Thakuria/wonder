"""Can ordinary inner solar system motion fit extra visits around an apparent slow group?"""
from reflex_dates import *
from season_fifth import negative
from orbit import Fit
from scipy.spatial import cKDTree
from sky import dot,basis
def track_grid(b):
    # Fit transverse motion to the anchor only. Search emission depth
    # and radial speed for otherwise conventional bound orbits.
    a=arc(b)
    z=np.geomspace(1.52,5.2,321)
    vz=np.linspace(-.009,.009,45)[:,None]
    s,l,rms=a.profile(z,vz)
    r=norm(s[:,:3])
    energy=2/r-dot(s[:,3:],s[:,3:])/SYSTEM
    h=np.cross(s[:,:3],s[:,3:])
    ecc=np.sqrt(np.maximum(0.,1-dot(h,h)*energy/SYSTEM))
    keep=(energy>1/7)&(energy<1/1.52)&(ecc<.61)&(r>1.49)
    return s[keep],a.epoch
def possible(b,y,x):
    t0=x.mjd
    epoch_data=track_grid(b)
    st,epoch=epoch_data
    print('states',len(st),flush=True)
    if not len(st):return {},epoch
    # Vote for a common correction to the measured anchor velocity on
    # two independent dates. Keep the best provisional state per pair.
    t,j=np.unique(y.utc.to_numpy(),return_inverse=True)
    B=basis(vec(x.ra,x.dec))[:2]
    track=vec(y.ra,y.dec)
    broad=3.8*max(.08,x.err)
    by_day={}
    for i,utc in enumerate(t):
        ix=np.flatnonzero(j==i)
        dt=(utc-t0)*24
        if abs(dt)<12 or abs(dt)>32*24:continue
        pos=predict(st,tdb(np.array([utc]))-epoch,observer(np.array([utc]),'X05'))[0][:,0]
        pairs=cKDTree(track[ix]).sparse_distance_matrix(cKDTree(pos),(abs(dt)*(broad+.12)+3.)/AS,output_type='coo_matrix')
        if not pairs.nnz:continue
        ids=ix[pairs.row]
        delta=(track[ids]-pos[pairs.col])@B.T*(AS/dt)
        by_day.setdefault(int(utc),[]).append(np.c_[ids,pairs.col,delta])
    print('votes',sum(len(z) for day in by_day.values() for z in day),flush=True)
    seeds={}
    for i,j in combinations(by_day,2):
        left=np.concatenate(by_day[i]);right=np.concatenate(by_day[j])
        tol=.045+.13*(abs(i-j)/20)**1.5
        a=np.c_[left[:,1],left[:,2:]]
        c=np.c_[right[:,1],right[:,2:]]
        matches=cKDTree(a).sparse_distance_matrix(cKDTree(c),tol,output_type='coo_matrix')
        if not matches.nnz:continue
        for l,r,e in zip(matches.row,matches.col,matches.data):
            key=int(left[l,0]),int(right[r,0])
            cost=(e/tol)**2+.6*sum(left[l,2:]**2+right[r,2:]**2)/broad**2
            if key not in seeds or cost<seeds[key][0]:seeds[key]=(cost,st[int(left[l,1])])
    return seeds,epoch
def scan(i,x):
    d=gather(x)
    b=d[d.oid==int(x['name'])]
    y=d[(abs(d.utc-x.mjd)>.48)&(abs(d.V-x.mag)<1.23)&(abs(d.utc-x.mjd)<32)].reset_index(drop=True)
    if not len(y) or len(b)<2:return
    print('tile',i,len(b),len(y),flush=True)
    seeds,epoch=possible(b,y,x)
    print(i,'candidate pairs',len(seeds),flush=True)
    results=[];used=set()
    t,ix=np.unique(d.utc.to_numpy(),return_inverse=True)
    targets=vec(d.ra,d.dec)
    for key,(cost,s) in sorted(seeds.items(),key=lambda v:v[1][0])[:140]:
        if (ROOT/'halt').exists() or (out/'stop').exists():return
        q=pd.concat([b,y.iloc[list(key)]]).sort_values('utc')
        if any(set(q.measurement_id)<=u for u in used):continue
        try:
            f=Fit(q.utc,'X05',q.ra,q.dec,.105,epoch=epoch,limits=(t.min()-2,t.max()+2)).solve(s)
            if f.rms>.16 or elements(f.state)['a']<1.4:continue
            rd,c,_=f.predict(t,'X05')
            delta=norm(targets-vec(*rd.T)[ix])*AS
            v=d[delta<.76].copy()
            v['miss']=delta[delta<.76]
            v=v.sort_values('miss').drop_duplicates('visit').sort_values('utc')
            if len(v)<len(q)+1:continue
            g=Fit(v.utc,'X05',v.ra,v.dec,.105,epoch=epoch).solve(f.state)
            e=elements(g.state)
            if g.rms>.18 or not (1.4<e['a']<10):continue
        except (ValueError,np.linalg.LinAlgError):continue
        used.add(frozenset(v.measurement_id))
        extra=v[~v.measurement_id.isin(q.measurement_id)]
        rec=dict(anchor=i,n=len(v),nights=v.utc.astype(int).nunique(),days=np.ptp(v.utc),epoch=epoch,
            training=' '.join(q.measurement_id.astype(str)),ids=' '.join(v.measurement_id.astype(str)),
            extra=len(extra),worst=extra.miss.max(),rms=g.rms,**e,**dict(zip(cols,g.state)))
        print(i,'arc',len(v),rec['nights'],'r a rms worst',np.round([e['r'],e['a'],g.rms,rec['worst']],4),flush=True)
        results.append(rec)
    if results:
        pd.DataFrame(results).to_csv(out/f'{i}-nearby.csv',index=False)
        d[d.measurement_id.isin(set.union(set(),*used))].to_csv(out/f'{i}-measurements.csv',index=False)
def run_all(minutes):
    p=pd.read_csv(out/'groups.csv',dtype={'name':str})
    end=time.monotonic()+minutes*60
    while True:
        for i in [3,1,4,5,8,9,11,0]+[j for j in p.index if j>11]:
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            if not (out/f'{i}.json').exists() or (out/f'{i}.near').exists():continue
            scan(i,p.loc[i])
            (out/f'{i}.near').write_text('checked')
        if time.monotonic()>=end:return
        time.sleep(59)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run_all(p.parse_args().minutes)
