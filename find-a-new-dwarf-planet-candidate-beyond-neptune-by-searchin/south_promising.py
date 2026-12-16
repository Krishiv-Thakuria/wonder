"""Find surviving mixed arcs and test all of their positions for background sources."""
from south_case import *
from south_expandedpriors import second,base
from decam_pairtractor import retrieve as tractor
from decam_angularmodels import proximity
short=area/'shortlist'

def tables():
    q=[];s=[]
    for f in sorted(area.glob('*-*/*/gravity.csv.gz')):
        v=pd.read_csv(f).assign(method=f.parent.parent.name,region=int(f.parent.name))
        q.append(v)
        s.append(pd.read_csv(f.parent/'seeds.csv.gz'))
    a=pd.concat(q,ignore_index=True)
    b=pd.concat(s,ignore_index=True).drop_duplicates('id')
    return a,b

def foreground():
    tables=[pd.read_csv(p,dtype={'label':str,'id':str}) for folder in (base,second,base.parent/"combined") for p in folder.glob('fine-*.csv')]
    d=pd.concat(tables,ignore_index=True).sort_values('arcsec').drop_duplicates('id')
    return d[d.arcsec<1.5].set_index('id')

def rank(a,b):
    known=foreground()
    v=a[(a.p>.025)&(a.spread<1.03)&(a.e<.95)&(a.q>18.)&(a.H<5.92)].copy()
    v['labels']=v.ids.map(lambda s:' '.join(known.label[k] for k in s.split() if k in known.index))
    v['key']=v.ids.map(lambda s:' '.join(sorted(s.split())))
    v['rank']=np.log(v.p)+.07*(5-v.H)-.008*v.inc-.75*v.spread-.38*v.e
    v=v.sort_values('rank',ascending=False).drop_duplicates('key')
    g=v[v.labels==''].copy()
    print('total',len(a),'quality',len(v),'unexplained',len(g),'low tilt',sum(g.inc<70),flush=True)
    return g
def check(a,b,limit=64):
    short.mkdir(exist_ok=True)
    v=rank(a,b)
    if not len(v):return
    v.to_csv(short/'candidate.csv',index=False)
    m=b[b.id.isin(' '.join(v.ids).split())].copy()
    pin=[]
    for f in sorted(short.glob('checked-*.csv')):
        pin.append(pd.read_csv(f))
    exist=set(pd.concat(pin).id) if pin else set()
    order=' '.join(v.ids).split()
    names=[k for k in dict.fromkeys(order) if k not in exist]
    if names and not stop():
        z=m.set_index('id').loc[names[:limit]].reset_index()
        key=len(pin)
        d=tractor(z,short/f'catalog-{key}.csv')
        p=proximity(z,d)
        p.to_csv(short/f'checked-{key}.csv',index=False)
        pin.append(p)
    if not pin:return
    t=pd.concat(pin).drop_duplicates('id').set_index('id')
    v=v[v.ids.map(lambda h:all(k in t.index for k in h.split()))].copy()
    for key in ['coincidence','extended']:
        v[key]=v.ids.map(lambda h:int(t.loc[h.split(),key].sum()))
    v['coincident1']=v.ids.map(lambda h:int((t.loc[h.split(),'sep']<.6).sum()))
    v.to_csv(short/'ranked.csv',index=False)
    print('checked',len(v),'all clear',sum(v.coincident1==0),flush=True)
    print(v.sort_values('coincident1').head(9)[['method','region','row','r','H','p','q','inc','spread','coincident1']].round(3).to_string(index=False))
    return v

if __name__=='__main__':check(*tables())
