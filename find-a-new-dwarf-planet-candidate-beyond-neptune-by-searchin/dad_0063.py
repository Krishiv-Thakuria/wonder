"""Cross-identify a second recovered arc using only later seasons for the orbit."""
from dad_0072 import saved,prior,fetch,Fit,cross,Time,AS,vec,norm,elements,np,pd,argparse,measured
from dad_cards import get
from sky import tdb


def later():
    out=[]
    for line in fetch(prior).read_text().splitlines():
        a=[s.strip() for s in line.split('|')]
        if 'GCT0063' not in a:continue
        i=a.index('GCT0063')
        out.append(('GCT0063',a[i+2],a[i+3],float(a[i+4]),float(a[i+5])))
    p=pd.DataFrame(out,columns=['name','code','date','ra','dec'])
    p['mjd']=Time(p.date.tolist(),format='isot').mjd
    return p.sort_values('mjd').reset_index(drop=True)


def report(live=False):
    path=saved/'dad-0063-search.csv'
    if live:measured('FUJ51Xp').to_csv(path,index=False)
    d=pd.read_csv(path)
    p=later()
    u=p[p.mjd>=57000].copy()
    assert d.mjd.max()<56800 and len(u)>10
    card=get('C674').rename(columns={'mjd_utc':'mjd','utc':'date'})
    card['name']='C674'
    f=Fit(u.mjd.values,u.code.values.astype('S3'),u.ra.values,u.dec.values,.15,
          limits=(float(tdb(d.mjd.min()))-3,float(tdb(u.mjd.max()))+3))
    f.solve(f.initial(46))
    print('later dates',len(u),u.mjd.min(),u.mjd.max(),'rms',f.rms,'elements',elements(f.state))
    for name,q in [('search',d),('C674',card)]:
        rd,c,_=f.predict(q.mjd.values,'W84')
        q['sep']=AS*norm(vec(*rd.T)-vec(q.ra,q.dec))
        q['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
        print(name,len(q),'nights',q.mjd.astype(int).nunique(),'median',q.sep.median(),'worst',q.sep.max(),
              'max major sigma',q.sigma.max(),flush=True)
    for name,q in [('GCT0063',p[p.code=='W84']),('C674',card[card.site=='W84'])]:
        direct=cross(d,q.reset_index(drop=True))
        print('shared with',name,len(direct),flush=True)
        d[name]=d.id.isin(direct.id) if len(direct) else False
    print(d[['id','mjd','mag','sep','sigma','GCT0063','C674']].round(5).to_string(index=False))
    h=d[d.sep<.7]
    print('within 0.7',len(h),'nights',h.mjd.astype(int).nunique(),'unshared',sum(~(h.GCT0063|h.C674)),'worst',h.sep.max())
    assert len(h)==16 and h.sep.max()<.215 and sum(~(h.GCT0063|h.C674))==11
    assert len(card)==10 and card.sep.max()<.46 and abs(elements(f.state)['a']-45.385)<.02
    return d


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    report(p.parse_args().live)
