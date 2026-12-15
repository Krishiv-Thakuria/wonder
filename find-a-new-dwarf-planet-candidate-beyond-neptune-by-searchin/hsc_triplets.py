"""Find distant triples in overlapping fields of anonymous Subaru observations."""
from hsc_all import *
from arc_nodes import Arc,limited
from io import StringIO
from contextlib import redirect_stdout
from known import Catalog
def select(d):
    p=d[(d.speed<=6.7)&(d.mjd>54500)&d.V.between(14,28.5)].sort_values('mjd').reset_index(drop=True)
    # Retain stationary-looking groups here. Their velocity still has to
    # agree with the fit to all positions across all three dates.
    return p
def boxes(p):
    vectors=vec(p.ra,p.dec)
    tree=cKDTree(vectors)
    cell=pd.DataFrame(dict(x=(p.ra//4).astype(int),y=(p.dec//4).astype(int)))
    for (i,j),z in cell.groupby(['x','y']).indices.items():
        a,b=int(i)*4+2,int(j)*4+2
        ids=tree.query_ball_point(vec(a,b),np.deg2rad(6.8))
        q=p.iloc[ids].sort_values('mjd').reset_index(drop=True)
        if q.night.nunique()>=3:yield (a,b),q,p.uid.to_numpy()[z]
def propose():
    d,_=get()
    p=select(d)
    counts=np.zeros(6,dtype='i8')
    allsets=[]
    n=0
    for center,x,owned in boxes(p):
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        a=Arc(x,'T09',center)
        use=x.uid.isin(owned).values
        n+=1
        with redirect_stdout(StringIO()):
            for i,j,k,g,h in a.triples(4,125,27.,650.,3.4):
                take=use[i]
                if not np.any(take):continue
                allsets.append(pd.DataFrame(dict(i=x.uid.values[i[take]],j=x.uid.values[j[take]],k=x.uid.values[k[take]],r=1/g[take],lever=h[take])))
        counts+=a.count
        if n%15==0:print('fields',n,counts[:4].tolist(),'proposals',sum(map(len,allsets)),flush=True)
    z=pd.concat(allsets,ignore_index=True)
    assert not z.duplicated(['i','j','k']).any()
    z.to_csv(area/'proposals.csv.gz',index=False)
    print('sample',len(p),p.night.nunique(),'boxes',n,'counts',counts[:4].tolist(),'candidates',len(z),flush=True)
def fit(d,r,free=False):
    f=Fit(d.mjd,'T09',d.ra,d.dec,.17)
    first=f.initial(r) if np.isscalar(r) else r
    return f.solve(first) if free else limited(f,first)
def solve():
    d,w=get()
    assert np.array_equal(d.uid,np.arange(len(d)))
    a=pd.read_csv(area/'proposals.csv.gz')
    cat=Catalog(root)
    out=[]
    known=set()
    for j,s in a.sort_values('lever',ascending=False).iterrows():
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        ids=s[['i','j','k']].to_numpy(int)
        if any(frozenset(ids)<=b for b in known):continue
        part=positions(d.loc[ids],w)
        try:
            f=fit(part,s.r)
            e=elements(f.state)
            if f.rms>.38 or e['a']<=0 or e['q']<5:continue
            t0=part.mjd.mean()
            nearby=d[(abs(d.mjd-t0)<160)&(abs(d.dec-part.dec.mean())<7)].copy()
            f.g=Gravity(t0-172,t0+172)
            sky,c,_=f.predict(nearby.mjd.to_numpy(),'T09')
            miss=AS*norm(vec(*sky.T)-vec(nearby.ra,nearby.dec))
            m=nearby[(miss<2.)&(abs(nearby.V-part.V.median())<1.6)].copy()
            keep=sorted(set(ids)|set(m.uid))
            if len(keep)>3:
                test=positions(d.loc[keep],w)
                h=fit(test,e['r'])
                if h.rms<.36 and elements(h.state)['a']>0:
                    f=h
                    part=test
                    e=elements(f.state)
                else:keep=sorted(ids)
            known.add(frozenset(keep))
            mid=part.iloc[len(part)//2]
            label,sep=cat.near(mid.mjd,'T09',mid.ra,mid.dec,1)[0]
            H=part.V.median()-10*np.log10(e['r'])
            z=dict(trial=j,ids=' '.join(map(str,keep)),names=' '.join(d.loc[keep].name),span=np.ptp(part.mjd),n=len(part),nights=part.mjd.astype(int).nunique(),
                   H=H,rms=f.rms,nearest=label,sep=sep,epoch=f.epoch,**e,**dict(zip(cols,f.state)))
            out.append(z)
            if H<6.6 or len(keep)>=5:print('case',j,z['names'][:100],len(part),'r H RMS',round(e['r'],2),round(H,2),round(f.rms,3),label,sep,flush=True)
        except (ValueError,np.linalg.LinAlgError,OverflowError):continue
    b=pd.DataFrame(out)
    b.to_csv(area/'sets.csv',index=False)
    print('sets',len(b),'unmatched',sum(b.sep>30),'bright',sum(b.H<6.6),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fit',action='store_true')
    if p.parse_args().fit:solve()
    else:propose()
