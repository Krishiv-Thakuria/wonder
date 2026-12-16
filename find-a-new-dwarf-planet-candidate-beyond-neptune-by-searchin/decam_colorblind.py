"""Search the complete NSC object catalog at triple detections and independent predictions."""
from decam_colorcheck import *
from decam_colorextra import forecast
from decam_fixed import neighbors
def targets(w):
    s=pd.read_csv(w/'labeled.csv')
    return s[(s.H<5.5)&(s.p>.01)&(s.q>10)&(s.e<1)&(s.known==0)].sort_values('H')
def circle(t,r):
    terms=[f'q3c_radial_query(ra,dec,{u.ra:.8f},{u.dec:.8f},{r:.8f})' for u in t.itertuples()]
    return ('select id,ra,dec,mjd,deltamjd,ndet,nphot,gmag,rmag,imag,zmag,class_star,flags,asemi,bsemi from nsc_dr2.object where ('+
        ' or '.join(terms)+') limit 15000')
def retrieve(t,dest,r):
    if not dest.exists():
        if (ROOT/'halt').exists() or (work/'stop').exists():raise SystemExit
        b=nsc(circle(t,r),timeout=150)
        if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=15000:raise ValueError(b[:100])
        write(dest,b)
    return pd.read_csv(dest)
def follow(fields):
    w=work/('union-'+'-'.join(map(str,fields)))
    u=w/'follow'
    u.mkdir(exist_ok=True)
    s=targets(w).reset_index(drop=True)
    if not len(s):return
    d=pd.read_csv(w/'rates.csv')
    anchors=d[d.id.isin(' '.join(s.ids).split())]
    print('trials',s.trial.tolist(),'groups',len(anchors),flush=True)
    path=u/'stars.csv.gz'
    live=not path.exists()
    z=retrieve(anchors,path,.0038)
    print('anchor IDs recovered',len(set(anchors.id)&set(z.id)),flush=True)
    persistent=z[z.deltamjd>3]
    if len(persistent):
        t=neighbors(persistent,anchors)
        print(t[['id','fixed','sepstar','rmag','ndet','deltamjd']].round(4).to_string(index=False),flush=True)
        t.to_csv(u/'stationary.csv',index=False)
    if live:time.sleep(85)
    ex=all_visits()
    raw=pd.concat([pd.read_csv(g) for i in fields for g in (work/f'{i:03d}').glob('exact-*/measure.csv.gz')]).drop_duplicates('measid')
    raw[raw.objectid.isin(anchors.id)].to_csv(u/'measure.csv.gz',index=False)
    s.to_csv(u/'four.csv',index=False)
    for j,x in s.iterrows():
        p=forecast(u,j,ex).drop_duplicates('night').head(17)
        if not len(p):continue
        t=p.assign(ra=p.pra,dec=p.pdec)
        p.to_csv(u/f'plan-{x.trial}.csv',index=False)
        dest=u/f'deep-{x.trial}.csv.gz'
        live=not dest.exists()
        a=retrieve(t,dest,.0032)
        print('track',x.trial,'predictions',len(t),'objects',len(a),flush=True)
        compare(t,a)
        if live:time.sleep(85)
def compare(t,a):
    if not len(a):return
    ij=np.argwhere(abs(a.mjd.to_numpy()[:,None]-t.mjd.to_numpy())<.055)
    if not len(ij):return
    q=a.iloc[ij[:,0]].copy()
    q['sep']=AS*norm(vec(q.ra,q.dec)-vec(t.ra,t.dec)[ij[:,1]])
    q['pred']=t.expnum.to_numpy()[ij[:,1]]
    q['sig']=t.sig.to_numpy()[ij[:,1]]
    print(q.nsmallest(4,'sep')[['id','pred','mjd','ndet','deltamjd','sep','sig']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    follow(p.parse_args().fields)
