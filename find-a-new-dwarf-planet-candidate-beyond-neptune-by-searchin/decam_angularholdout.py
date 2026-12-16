"""Predict unused detections from each distinct, fitted, three-season alternative."""
from decam_angulargravity import *
from canfind_chain import residual
def audit(w,ex):
    p=w/'long'
    dest=p/'three'
    q=pd.read_csv(dest/'orbits.csv')
    x=pd.read_csv(p/'motion.csv')
    s=pd.read_csv(p/'family.csv')
    y=timed(pd.read_csv(dest/'measure.csv.gz'),ex)
    plan=pd.read_csv(w/'plan.csv')
    t=plan[plan.night==58540].iloc[0]
    catalog=pd.read_csv(w/'others.csv.gz')
    a=catalog[abs(catalog.mjd-t.mjd)<.0001+catalog.deltamjd*.7]
    rows=[]
    for i,r in q.iterrows():
        b=y[y.objectid.isin([r.seed,r.other])]
        d=pd.concat([x,b],ignore_index=True)
        f=Fit(d.mjd,'W84',d.ra,d.dec,d.sig,epoch=s.epoch.iloc[0],limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
        assert abs(f.rms-r.rms)<.001
        assert min(abs(d.mjd-t.mid))>50
        pos,c,_=f.predict(np.array([t.mid]),'W84')
        sig=np.sqrt(np.linalg.eigvalsh(c)[0,1])
        miss=AS*norm(vec(*pos.T)-vec(a.ra,a.dec))
        k=miss.argmin()
        margin=t['pad']-AS*norm(vec(*pos[0])-vec(t.pra,t.pdec))
        rows.append(dict(i=i,depth=t.limitV,id=a.iloc[k].id,margin=margin,gap=miss[k],sig=sig,ratio=miss[k]/np.hypot(.22,sig),
                 width=r.width,dV=r.dV,H=r.H,ra=pos[0,0],dec=pos[0,1]))
    result=pd.DataFrame(rows)
    print('test',t.expnum,'predictions',len(result),'catalog',len(a),'margin min',result.margin.min(),'gap min',result.gap.min(),'ratio min',result.ratio.min())
    print(result.nsmallest(6,'gap').round(4).to_string(index=False))
    print('H range',q.H.min(),q.H.max(),'distances',q.r.min(),q.r.max())
    print('with cuts',result[result.width&(result.dV<.7)].nsmallest(4,'gap').round(4).to_string(index=False))
    return result
if __name__=='__main__':
    w=ROOT/'angular'/'single'/'stitch'/'119349_8474'
    audit(w,all_visits()).to_csv(w/'long'/'three'/'hold.csv',index=False)
