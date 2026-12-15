"""Search all additional dates in the deep and wide DECam fields and test for slow motion."""
from north_check import *
from known import Catalog
from ztf_sparse import seasons
from galactic_case import omitted
from scipy.spatial import cKDTree
from survey_api import nsc,write

sub=[(0,base/'dense'),(16,out),(27,out)]


def series():
    for i,source in sub:
        p=source/f'{i:03d}'
        a=pd.read_csv(p/'trials.csv')
        a=a[a.hold<1.].copy()
        d=pd.read_csv(p/'support.csv')
        yield i,p,a,d


def gather():
    cat=Catalog()
    stats=[]
    stars=[]
    fits=[]
    pts=[]
    ex=all_visits()
    centers=fields()
    for i,p,a,d in series():
        r=centers[centers.tile==i].iloc[0]
        raw=pd.read_csv(base/f'{i:03d}.csv.gz')
        q=sample(raw,ex)
        m=q.mjd.to_numpy()
        t,index=np.unique(m,return_inverse=True)
        u=vec(q.ra,q.dec)
        for j,x in a.iterrows():
            rows=d[d.id.isin(x.ids.split())].sort_values('mjd')
            assert len(rows)==5
            pts.append(rows.assign(tile=i,case=j))
            g=Fit(rows.mjd.values,'W84',rows.ra.values,rows.dec.values,.20,epoch=x.epoch,limits=(t.min()-4,t.max()+4)).solve(x[cols].values.astype(float))
            b,c,_=g.predict(t,'W84')
            sky=vec(*b.T)
            sep=AS*norm(sky[index]-u)
            err=np.sqrt(np.linalg.eigvalsh(c)[:,1])
            distinct=np.min(abs(t[:,None]-rows.mjd.values),axis=1)>.50
            covers=AS*norm(sky-vec(r.ra,r.dec))<(r.radius-.005)*3600
            use=distinct[index]
            near=use&(sep<3.)
            control=use&(sep<np.maximum(1.,err[index]*4))
            best=np.argmin(np.where(use,sep,np.inf))
            f=rows.iloc[0]
            name,gap=cat.near(f.mjd,'W84',f.ra,f.dec,1)[0]
            ns=len(np.unique(seasons(rows.mjd.values,f.ra)))
            result=dict(tile=i,case=j,other=sum(use),nights=len(np.unique(t[distinct&covers].astype(int))),
              inside3=sum(near),inside4s=sum(control),best=q.id.iloc[best],sep=sep[best],sigma=err[index[best]],
              epoch=x.epoch,rms=g.rms,hold=x.hold,span=x.span,seasons=ns,H=x.H,nearest=name,known=gap,
              **elements(g.state),**dict(zip(cols,g.state)))
            print('case',i,j,'seasons',ns,'other',sum(use),'night coverage',result['nights'],'closest',round(sep[best],3),
                  'sigma',round(result['sigma'],3),'4sigma',sum(control),'MPC',name,gap,flush=True)
            fits.append(result)
            for k in np.flatnonzero(near|control):
                stars.append(dict(tile=i,case=j,sep=sep[k],sigma=err[index[k]],id=q.id.iloc[k],mjd=m[k],
                    ra=q.ra.iloc[k],dec=q.dec.iloc[k],V=q.V.iloc[k],expnum=q.expnum.iloc[k]))
    pd.DataFrame(fits).to_csv(saved/'outer-cases.csv',index=False)
    pd.concat(pts,ignore_index=True).to_csv(saved/'outer-observed.csv',index=False)
    if stars:pd.DataFrame(stars).to_csv(saved/'outer-near.csv',index=False)


def reference():
    d=pd.read_csv(saved/'outer-observed.csv')
    paths=[]
    for k in range(0,len(d),14):
        if (ROOT/'halt').exists():return
        s=d.iloc[k:k+14]
        cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.005)'%(r.ra,r.dec) for r in s.itertuples()]
        sql='select id,ra,dec,ndet,deltamjd,gmag,rmag,imag,zmag from nsc_dr2.object where ndet>=3 and deltamjd>90 and ('+' or '.join(cones)+')'
        path=base/f'stars{k}.csv.gz'
        if not path.exists():
            raw=nsc(sql)
            if not raw.startswith(b'id,ra,'):raise ValueError(raw[:90])
            write(path,raw)
            time.sleep(22)
        x=pd.read_csv(path)
        tree=cKDTree(vec(x.ra,x.dec))
        for shift in (0,6,-6,12,-12):
            dist,idx=tree.query(vec(s.ra,s.dec+shift/3600))
            y=x.iloc[idx].copy()
            y['anchor']=s.id.values
            y['shiftdec']=shift
            y['sep']=dist*AS
            paths.append(y)
        print(k,'stars',len(x),'matches',sum(paths[-5].sep<.7),flush=True)
    pd.concat(paths,ignore_index=True).to_csv(saved/'outer-background.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--reference',action='store_true')
    p.add_argument('--skybot',action='store_true')
    args=p.parse_args()
    if args.skybot:identify(pd.read_csv(saved/'outer-observed.csv'))
    elif args.reference:reference()
    else:gather()
