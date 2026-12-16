"""Cross-check all positions against deeper images and predict outside the fitted nights."""
from decam_transferfit import *
from decam_angularmodels import proximity,retrieve
from decam_colorblind import retrieve as local
from south_fifth import predictions,compare
import hashlib
def sample(which):
    p=out/which
    p.mkdir(exist_ok=True)
    if (p/'seeds.csv.gz').exists():return p,pd.read_csv(p/'selection.csv'),pd.read_csv(p/'seeds.csv.gz')
    a=pd.read_csv(out/'fits.csv')
    t=a[(a.p>.005)&(a.e<1)&(a.q>15)&(a.H<6.5)&(a.spread<1.6)&(a['shape']>.64)]
    t=t.sort_values(['shape','p'],ascending=False)
    if which!='initial':
        done=set(pd.read_csv(out/'initial'/'selection.csv').ids)
        t=t[~t.ids.isin(done)]
    t=t.reset_index(drop=True)
    t['trial']=t.index
    if not len(t):return
    z=raw(set(' '.join(t.ids).split()))
    ex=all_visits()
    x=timed(z[z.exposure.isin(ex.exposure)],ex)
    x=x.assign(id=x.objectid,code='W84',sigma=x.sig)
    t.to_csv(p/'selection.csv',index=False)
    x.to_csv(p/'seeds.csv.gz',index=False)
    print('sample',len(t),'observations',len(x),'groups',x.id.nunique(),flush=True)
    return p,t,x

def background(p,t,x):
    x=x.groupby('id')[['mjd','ra','dec','V']].mean().reset_index()
    rows=[]
    for i in range(0,len(x),46):
        if stop():return
        b=x.iloc[i:i+46]
        f=p/f'dr10-{i}.csv'
        fresh=not f.exists()
        q=proximity(b,retrieve(b,f))
        rows.append(q)
        if fresh:time.sleep(84)
    d=pd.concat(rows,ignore_index=True)
    d.to_csv(p/'stations.csv',index=False)
    k=d.set_index('id')
    t=t.copy()
    t['near']=t.ids.map(lambda s:int(sum(k.loc[s.split()].coincidence)))
    t['extended']=t.ids.map(lambda s:int(sum(k.loc[s.split()].extended)))
    t.to_csv(p/'audit.csv',index=False)
    print('background matches',t.near.value_counts().to_dict(),flush=True)
    return t
def predict_out(p,t,x):
    f=p/'plan.csv'
    if f.exists():return pd.read_csv(f)
    ex=all_visits()
    frames=[]
    for i,r in t.iterrows():
        if r.near>=2 or stop():continue
        c,e=predictions(r,x,ex,min_groups=3,max_spread=1.6)
        if e is None or not len(e):continue
        y=x[x.id.isin(r.ids.split())]
        dt=abs(e.mid.to_numpy()[:,None]-y.mjd.to_numpy()).min(axis=1)
        frames.append(e.assign(trial=r.trial,other=dt>123))
    if frames:
        a=pd.concat(frames,ignore_index=True).sort_values(['other','score'],ascending=False)
        a.to_csv(f,index=False)
        print('test dates',len(a),'separate season',sum(a.other),flush=True)
        return a
def query_window(b,p,j):
    # The live service may cap a group of cones before all positions
    # are covered. Retry those windows as smaller, independent calls.
    f=p/f'hold-{j}.csv.gz'
    fresh=not f.exists()
    if stop():raise SystemExit
    try:v=local(b.assign(ra=b.pra,dec=b.pdec),f,.0067)
    except ValueError as err:
        if len(b)<2 or not str(err).startswith("b'id,ra,dec"):raise
        time.sleep(105)
        n=len(b)//2
        u=query_window(b.iloc[:n],p,str(j)+'a')
        v=query_window(b.iloc[n:],p,str(j)+'b')
        return pd.concat([u,v],ignore_index=True)
    if fresh:time.sleep(97)
    return compare(b,v)
def check(which):
    p,t,x=sample(which)
    a=background(p,t,x)
    y=predict_out(p,a,x)
    if y is None:return
    rows=[]
    for j in [0,*range(46,len(y),19)]:
        b=y.iloc[j:j+(46 if j==0 else 19)]
        if stop():return
        u=query_window(b,p,j)
        if len(u):
            rows.append(u)
            d=pd.concat(rows,ignore_index=True).sort_values('sig')
            d.to_csv(p/'near.csv',index=False)
            print(j,'min',d.sig.min(),d.err.min(),flush=True)
if __name__=='__main__':check('initial')
