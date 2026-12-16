"""Look for coincident DR10-South sources behind eligible three-season fits."""
from decam_angularbest import choose,work
from decam_pairtractor import retrieve,ROOT,norm,vec,AS
import pandas as pd,numpy as np
import time,hashlib
def select(ids):
    orbits=[]
    pts=[]
    for i in ids:
        a=choose(i)
        if not len(a):continue
        w=work/str(i)
        b=pd.read_csv(w/'verified.csv')
        b=b[b.id.isin(' '.join(a.ids).split())].copy()
        orbits.append(a)
        pts.append(b)
    a=pd.concat(orbits,ignore_index=True).sort_values(['width','ranking'],ascending=False)
    b=pd.concat(pts,ignore_index=True).drop_duplicates('id')
    order=pd.unique(np.array(' '.join(a.ids).split()))
    return a,b.set_index('id').loc[order].reset_index()
def proximity(b,d):
    b=b.copy()
    if len(d):
        gap=AS*norm(vec(b.ra,b.dec)[:,None]-vec(d.ra,d.dec))
        q=d.iloc[gap.argmin(axis=1)].copy()
        z=gap.min(axis=1)
        b['sep']=z
        b['type']=np.where(z<1.5,q.type,'')
        for v in 'griz':
            sn=q['flux_'+v]*np.sqrt(q['flux_ivar_'+v])
            b[v]=np.where(z<1.5,sn,0.)
    else:
        b['sep']=np.inf
        b['type']=''
        for v in 'griz':b[v]=0.
    b['bands5']=(b[list('griz')]>5).sum(axis=1)
    b['coincidence']=(b.sep<.7)&(b.bands5>=2)
    b['extended']=b.coincidence&b.type.str.strip().isin(['EXP','REX','SER','DEV'])
    return b
def score(a,b):
    d=b.set_index('id')
    t=a[a.ids.map(lambda s:all(k in d.index for k in s.split()))].copy()
    for key in ['coincidence','extended']:
        t[key]=t.ids.map(lambda s:int(d.loc[s.split(),key].sum()))
    t['minsep']=t.ids.map(lambda s:d.loc[s.split(),'sep'].min())
    print('tested',len(b),'anchors',sum(b.coincidence),'extended',sum(b.extended),'trials',len(t),'histogram',t.coincidence.value_counts().to_dict(),'extended flags',t.extended.value_counts().to_dict(),flush=True)
    return t
def search(ids,location,wide=False):
    p=work/location
    p.mkdir(exist_ok=True)
    a,b=select(ids)
    if not wide:
        a=a[a.width].copy()
        b=b[b.id.isin(' '.join(a.ids).split())]
    a.to_csv(p/'input.csv',index=False)
    b.to_csv(p/'anchors.csv',index=False)
    frames=[]
    for j in range(0,len(b),39):
        if (ROOT/'halt').exists() or (work/'stop').exists():break
        q=b.iloc[j:j+39]
        tag=hashlib.sha256(' '.join(q.id).encode()).hexdigest()[:12]
        f=p/f'sources-{j}-{tag}.csv'
        live=not f.exists()
        d=retrieve(q,f)
        z=proximity(q,d)
        frames.append(z)
        r=pd.concat(frames)
        t=score(a,r)
        r.to_csv(p/'checked.csv',index=False)
        t.to_csv(p/'ranked.csv',index=False)
        if live and j+39<len(b):time.sleep(103)
    return t
if __name__=='__main__':search(range(1000,1053),'models-52')
