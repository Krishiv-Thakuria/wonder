"""Verify the 116 au background and the 96 au additional apparent match."""
from rubin_cosmos import *
from stripe_deep import analyze
from types import SimpleNamespace


def test(live):
    f,t,l,m=read('cosmos')
    c=pd.read_csv(out/'cosmos-coverage.csv',dtype={'nearest':str,'closest':str})
    x=pd.read_csv(out/'cosmos-extra.csv')
    for i,k in [(15,8),(21,10)]:
        p=t[(t.tile==i)&(t.case==k)].iloc[0]
        b=m.loc[list(map(int,p.ids.split()))]
        print('field',i,'case',k)
        for day,h in b.groupby(b.utc.astype(int)):
            print(day,len(h),'reference/alert',round(np.median(h.templateflux/h.psfflux),3),
                  'median reliability',round(h.reliability.median(),3))
    if live:
        a=raw(21)
        q=c[(c.tile==21)&(c['case']==10)&(c.near<1.5)].iloc[0]
        u=x[x.measurement_id==int(q.nearest)].iloc[0]
        near=AS*norm(vec(a.ra,a.dec)-vec(u.ra,u.dec))
        y=a[(near<130)&(abs(a.utc-u.utc)<.093)&(abs(a.V-u.V)<1.4)&(~a.isnegative)&(~a.isdipole)]
        trail=trace(y.sort_values('utc'),u)
        print('other night motion',None if not trail else {k:v for k,v in trail.items() if k!='trail'})
        if trail:a[a.measurement_id.astype(str).isin(trail['trail'].split())].to_csv(out/'cosmos-checktrail.csv',index=False)
        d=t[(t.tile==15)&(t.case==8)].iloc[0]
        z=m.loc[list(map(int,d.ids.split()))]
        v=z[z.utc.astype(int)==61090]
        src=SimpleNamespace(id='R'+str(v.oid.iloc[0]),ra=v.ra.mean(),dec=v.dec.mean())
        e=analyze(src)
        e.to_csv(out/'cosmos-background.csv',index=False)
    if (out/'cosmos-checktrail.csv').exists():
        z=pd.read_csv(out/'cosmos-checktrail.csv').sort_values('utc')
        print('extra alert within a trail of',len(z),'slope, travel, RMS',np.round(slopes(z),4))
    if (out/'cosmos-background.csv').exists():
        print(pd.read_csv(out/'cosmos-background.csv').round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    test(p.parse_args().live)
