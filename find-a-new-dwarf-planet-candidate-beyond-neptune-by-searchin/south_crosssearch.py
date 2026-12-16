"""Enumerate cross-survey three-season paths with measured brightness at every visit."""
from south_crossfields import *
from season_fifth import negative

def build_at(p,middle=False):
    p.mkdir(exist_ok=True,parents=True)
    src=Path('middle_pair.cpp' if middle else 'ztf_sparse.cpp').read_text()
    src=src.replace('#include "middle_pair.cpp"',Path('middle_pair.cpp').read_text())
    src=src.replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    src=src.replace('1./54.','1./36.').replace('1./49.','1./33.')
    # The sign of the magnitude encodes the survey. Never count four
    # visits to the same instrument as an independent cross-survey test.
    compare='((a.m>0)==(b.m>0)&&(a.m>0)==(c.m>0)&&(a.m>0)==(p[k].m>0))'
    if middle:
        src=src.replace('1./50)','1./35)').replace('dt*87+1.','dt*128+1.').replace('dt<1.45','dt<.58').replace('dt>120','dt>42')
        for x,y in [('a','b'),('p[i]','a'),('p[i]','b'),('p[l]','a'),('p[l]','b'),('p[l]','p[i]')]:
            before=f'abs({x}.m-{y}.m)'
            assert before in src
            src=src.replace(before,f'abs(abs({x}.m)-abs({y}.m))')
        test=compare.replace('c.m','p[i].m').replace('p[k].m','p[l].m')
        src=src.replace('if(!profile(p[i],a,b,p[l]',f'if({test})continue;if(!profile(p[i],a,b,p[l]')
    else:
        prefix,src=src.split('extern "C" int edge_pair')
        src=src.replace('1./51.','1./35.').replace('86+2.','128+2.')
        src=src.replace('cnt[0]++;','if(abs(abs(a.m)-abs(b.m))>1.15)continue;cnt[0]++;')
        src=src.replace('cnt[2]++;','if(abs(abs(a.m)-abs(c.m))>1.15||abs(abs(b.m)-abs(c.m))>1.15)continue;cnt[2]++;')
        src=src.replace('cnt[4]++;',f'if({compare}||abs(abs(p[k].m)-abs(c.m))>1.15)continue;cnt[4]++;')
        src=prefix+'extern "C" int edge_pair'+src
    lib=p/'match.so'
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','-x','c++','-I.','-','-o',lib],check=True,input=src,text=True)
    f=getattr(ct.CDLL(str(lib.resolve())),'bridge' if middle else 'edge_pair')
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*(1 if middle else 3)
    f.restype=ct.c_int
    return f

def assemble(r,x,tree,clean=True):
    ids=tree.query_ball_point(vec(r.ra,r.dec),3600*(r.size+4.2)/AS)
    d=pd.concat([x.iloc[ids],pd.read_csv(area/f'w84-{r.field:04d}.csv.gz')],ignore_index=True)
    if clean:
        ok=(d.sharp>.55)&(d['flags']==0)&(d.V<22.45)
        d=d[ok].copy()
    d=d.sort_values(['mjd','ra','id']).reset_index(drop=True)
    ij=cKDTree(vec(d.ra,d.dec)).query_pairs(1.15/AS,output_type='ndarray')
    drop=np.unique(ij[np.abs(np.diff(d.mjd.to_numpy()[ij],axis=1)[:,0])>1.])
    d=d.drop(index=drop).reset_index(drop=True)
    assert d.id.is_unique
    return d

def trialset(r,d,fn,p,middle=False):
    c=(r.ra,r.dec)
    g,o=geometry(d,c)
    g[:,6]=np.where(d.code==site,1.,-1.)*d.V
    ix=np.lexsort((g[:,1],g[:,0]))
    x=np.ascontiguousarray(g[ix],dtype='f8')
    src=p/'raw.part'
    count=np.zeros(8 if middle else 6,dtype='i8')
    try:
        args=[x.ctypes.data,len(x),str(src).encode(),count.ctypes.data]+([2150.] if middle else [42.,2150.,.58])
        code=fn(*args)
        if code:raise ValueError((code,count))
        a=pd.read_csv(src)
    finally:src.unlink(missing_ok=True)
    for k in keys:a[k]=ix[a[k].to_numpy(dtype=int)]
    if not len(a):return count,a
    ids=a[keys].to_numpy()
    dy=np.diff(seasons(d.mjd.to_numpy()[ids],c[0]),axis=1)
    ok=((dy[:,0]>0)&(dy[:,1]==0)&(dy[:,2]>0)) if middle else ((dy[:,1]>0)&((dy[:,0]>0)^(dy[:,2]>0)))
    assert np.all(np.ptp(np.sign(g[:,6][ids]),axis=1)>0.)
    a['spread']=np.ptp(d.V.to_numpy()[ids],axis=1)
    a=a[ok&(a.spread<1.15)]
    v=vec(d.ra,d.dec)
    t=tdb(d.mjd.to_numpy())
    blocks=[]
    for j in range(0,len(a),1200):
        b=a.iloc[j:j+1200].copy()
        h=b[keys].to_numpy()
        s,epoch=initial(b,h,c,v,o,t)
        y,err=refine(s,t[h]-epoch[:,None],o[h],v[h])
        b[statecols]=y
        b['rms']=err
        b['epoch']=epoch
        b['r']=norm(y[:,:3])
        b['H']=np.median(d.V.to_numpy()[h],axis=1)-10*np.log10(b.r)
        b['southern']=(d.code.to_numpy()[h]==site).sum(axis=1)
        b=b[(b.rms<.38)&(b.r>35.)&(b.H<6.6)&negative(y)]
        if len(b):blocks.append(b)
    return count,pd.concat(blocks,ignore_index=True) if blocks else a.iloc[:0]

def run(middle=False,clean=True,limit=17000,minutes=180):
    label=('middle' if middle else 'edges')+('-clean' if clean else '-wide')
    p=area/label
    fn=build_at(p,middle)
    x=south()
    tree=cKDTree(vec(x.ra,x.dec))
    table=pd.read_csv(area/'fields.csv')
    table['n']=table.clean+table.good if clean else table.nw+table.ns
    end=time.monotonic()+minutes*60.
    for r in table.sort_values('n').itertuples():
        if stop() or (area/'stop').exists() or time.monotonic()>end:break
        if r.n>limit:continue
        w=p/str(r.field)
        if (w/'stats.json').exists():continue
        d=assemble(r,x,tree,clean)
        if d.code.nunique()!=2:continue
        w.mkdir(exist_ok=True)
        start=time.monotonic()
        print('begin',r.field,len(d),flush=True)
        cnt,q=trialset(r,d,fn,w,middle)
        if len(q):
            d.iloc[np.unique(q[keys].to_numpy())].to_csv(w/'seeds.csv.gz',index_label='idx')
            q.to_csv(w/'states.csv.gz',index=False)
        print('field',r.field,'counts',cnt.tolist(),'states',len(q),'sec',round(time.monotonic()-start,2),flush=True)
        (w/'stats.json').write_text(json.dumps(dict(n=len(d),south=int(sum(d.code==site)),counts=cnt.tolist(),trials=len(q))))
        if sum(f.stat().st_size for f in p.glob('*/*.gz'))>70e6:return
if __name__=='__main__':run()
