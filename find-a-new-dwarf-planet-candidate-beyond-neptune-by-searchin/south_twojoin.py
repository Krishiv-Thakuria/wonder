"""Fit motion at exactly two visits and direction alone at the third."""
from south_twomotions import *
def build():
    src=Path('parallax3.cpp').read_text()
    # A zero lever identifies the visit that contributes no angular rate.
    # Prepare the permissible middle rows once, in increasing time order.
    edits=[
    ('double g0=1./maxr', '''vector<int> index[2];
    for(int j=0;j<n;j++)index[slopes[j].lever>0.].push_back(j);
    double g0=1./maxr'''),
    ('auto &c=p[k];', '''auto &c=p[k];
            int missing=(slopes[i].lever==0.)+(slopes[k].lever==0.);
            if(missing==2)continue;'''),
    ('for(int j=first;j<k&&year[j]<year[k];j++){','''auto &middle_rows=index[missing];
            auto lo=lower_bound(middle_rows.begin(),middle_rows.end(),first);
            for(auto it=lo;it!=middle_rows.end() && *it<k && year[*it]<year[k];it++){
                int j=*it;'''),
    ('double t=b.t-a.t;', '''double t=b.t-a.t;
                double strength=0.;
                for(int ix: {i,j,k}){
                    auto &m=slopes[ix];
                    strength+=size2(m.u)*m.lever*m.lever/(m.scatter*m.scatter);
                }
                if(strength<11.5)continue;''')]
    for old,new in edits:
        assert src.count(old)==1
        src=src.replace(old,new)
    p=base/'link.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',p],check=True,text=True,input=src)
    f=ct.CDLL(str(p.resolve())).triples
    f.argtypes=[ct.c_void_p]*4+[ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*5
    f.restype=ct.c_int
    return f
def link(fn,d,w,center):
    t0=time.monotonic()
    pa.parallax3.coords=pa.mixedcoords
    pa.parallax3.rates=pa.mixedrates
    d=d.iloc[np.argsort(pa.mixedcoords(d,center)[:,0])].reset_index(drop=True)
    counts=np.zeros(6,dtype='i8')
    rows=[]
    for j in range(0,len(d),620):
        if stop():return
        own=np.arange(len(d))//620==j//620
        q,n=pa.search(fn,d,own,center,'mixed',w,low=31.,high=720.,span=3900.,Hlim=6.18,loss=21.)
        counts+=n
        for k in range(0,len(q),1850):
            b=pa.seeds(q.iloc[k:k+1850],d,center)
            if not len(b):continue
            ix=b[pa.keys3].to_numpy(int)
            assert np.all((d.code.to_numpy()[ix]=='Q55').sum(axis=1)==1)
            b['spread']=np.ptp(d.V.to_numpy()[ix],axis=1)
            b['kind']=[' '.join(x) for x in d.source.to_numpy()[ix]]
            b['V']=np.median(d.V.to_numpy()[ix],axis=1)
            v=pa.mixedrates(d,center,None,None)
            power=(v[:,0]**2+v[:,1]**2)*(v[:,5]/v[:,6])**2
            b['power']=power[ix].sum(axis=1)
            b['gain']=b.power-b.loss
            rows.append(b)
    a=pd.concat(rows,ignore_index=True) if rows else pd.DataFrame()
    if len(a):a.drop(columns=pa.keys3).to_csv(w/'states.csv.gz',index_label='trial')
    record=dict(tile=int(w.name),counts=counts.tolist(),fits=len(a),seconds=round(time.monotonic()-t0,3))
    print(record,flush=True)
    (w/'stats.json').write_text(json.dumps(record))
def run():
    fn=build()
    for r in pd.read_csv(base/'layout.csv').itertuples():
        if stop():return
        w=base/str(r.tile)
        if (w/'stats.json').exists():continue
        d=pd.read_csv(w/'input.csv.gz')
        link(fn,d,w,(r.ra,r.dec))
if __name__=='__main__':run()
