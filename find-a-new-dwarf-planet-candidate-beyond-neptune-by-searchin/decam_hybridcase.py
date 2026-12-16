"""Individual measurements and out-of-season predictions for the double hit in the CDFS."""
from decam_hybridheld import *
from south_fifth import compare
from survey_api import write,nsc
from ztf_sparse import seasons
def data(w,j):
    p=w/f'case-{j}'
    p.mkdir(exist_ok=True)
    r=pd.read_csv(w/'checked.csv').set_index('index').loc[j]
    a=pd.read_csv(w/'input.csv').iloc[j]
    d=pd.read_csv(w/'measure.csv.gz')
    x=d[d.objectid.isin(a['all'].split())].copy()
    h=pd.read_csv(w/'unused.csv.gz')
    h=h[(h.trial==j)&(h.control==0)&(h.sigma<3.6)&(h.sep<1.6)&(abs(h.dV)<1.1)]
    if len(h) and not (ROOT/'halt').exists():
        y=measure(h.assign(ndet=1),p)
        x=pd.concat([x,y],ignore_index=True)
    ex=all_visits()
    e=ex[ex.exposure.isin(x.exposure)]
    e.to_csv(p/'visits.csv',index=False)
    z=timed(x,e)
    x.to_csv(p/'positions.csv',index=False)
    return z,r,p,h.id.to_list(),ex
def test(z,r,extra):
    years=seasons(z.mjd.to_numpy(),z.ra.mean())
    print('seasons',years,flush=True)
    for ids in [[],*[[s] for s in extra],extra]:
        y=z[~z.objectid.isin(ids)]
        f=Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=r.epoch,limits=(55000.,62000.)).solve(r[cols].to_numpy(float))
        el=elements(f.state)
        print('omit',ids,'positions',len(y),'rms',round(f.rms,4),'p',round(chi2.sf(f.chi2,2*len(y)-6),8),
            'r, q',round(el['r'],3),round(el['q'],3),'max',round(max(norm(f.res)),3),flush=True)
        if not ids:full=f
    print(z[['objectid','mjd','V','sig','fwhm','flags','expnum']].assign(res=norm(full.res)).round(4).to_string(index=False),flush=True)
    return f,full
def unused(z,f,ex,j):
    width=AS*norm(vec(ex.ra,ex.dec)-vec(z.ra.mean(),z.dec.mean()))
    y=ex[(width<9.*3600)&(ex.depth95>z.V.median()-.55)].copy()
    y['mid']=y.mjd+y.exptime/172800.
    y['night']=(y.mid-.6).astype(int)
    y['year']=seasons(y.mid.to_numpy(),z.ra.mean())
    y=y[~y.night.isin((z.mjd-.6).astype(int))]
    u,c,_=f.predict(y.mid,'W84')
    y['formal']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    y['pra'],y['pdec']=u.T
    y['sep']=AS*norm(vec(y.ra,y.dec)-vec(*u.T))/3600
    y['score']=y.depth95-.41*y.sep-.31*y.formal-.39*y.fwhm
    y=y[(y.sep<1.06)&(y.formal<5)].sort_values('score',ascending=False).drop_duplicates('night')
    y['rank']=y.groupby('year').score.rank(ascending=False)
    print('nights',y.groupby('year').size().to_dict(),flush=True)
    return y.sort_values(['rank','score'],ascending=[True,False]).head(114).assign(trial=j)
def check_all(p):
    # Date-limited cones prevent deep fields from saturating the row limit.
    y=pd.read_csv(p/'plan.csv')
    rows=[]
    for k in range(0,len(y),36):
        if (ROOT/'halt').exists():return
        t=y.iloc[k:k+36]
        f=p/f'constrained-{k}.csv.gz'
        live=not f.exists()
        if live:
            terms=[f'(q3c_radial_query(ra,dec,{r.pra:.8f},{r.pdec:.8f},.0066) and mjd between {r.mid-.09001:.6f} and {r.mid+.09001:.6f})' for r in t.itertuples()]
            sql='select id,ra,dec,mjd,deltamjd,ndet,nphot,gmag,rmag,imag,zmag,class_star,flags,asemi,bsemi from nsc_dr2.object where deltamjd<.36 and ('+' or '.join(terms)+') limit 15000'
            b=nsc(sql,timeout=190)
            if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=15000:raise ValueError(b[:83])
            write(f,b)
        d=pd.read_csv(f)
        a=compare(t,d)
        print('nights',len(t),'objects',len(d),'within cone',len(a),flush=True)
        if len(a):
            rows.append(a)
            v=pd.concat(rows,ignore_index=True).sort_values('sig')
            v.to_csv(p/'near.csv',index=False)
            print(a[['id','expnum','mjd','err','sig']].head(5).round(3).to_string(index=False),flush=True)
        if live and k+36<len(y):time.sleep(92)

def run(j):
    z,r,p,extra,ex=data(workspace/'audit',j)
    f,g=test(z,r,extra)
    y=unused(z,f,ex,j)
    if not len(y):return
    y.to_csv(p/'plan.csv',index=False)
    if extra and not (p/'constrained-0.csv.gz').exists():time.sleep(94)
    check_all(p)
if __name__=='__main__':run(31)
