"""Refit multicolor links with each constituent DECam observation and predict whole omitted nights."""
from decam_colorid import *
from sky import basis
from orbit import Gravity
def timed(m,ex):
    z=m.merge(ex[['exposure','expnum','exptime','mjd']].rename(columns={'mjd':'start'}),how='left',on='exposure',validate='many_to_one')
    assert np.all(abs(z.start-z.mjd)<.00001)
    z['mjd']=z.mjd+z.exptime/172800.
    z['V']=z.mag_auto+z['filter'].str.lower().map(colors)
    z['sig']=np.clip(np.hypot(z.raerr,z.decerr)/np.sqrt(2.)+.035,.105,.265)
    return z.sort_values('mjd').reset_index(drop=True)
def run(w,ex,verbose=True):
    a=pd.read_csv(w/'four.csv')
    raw=pd.read_csv(w/'measure.csv.gz')
    d=pd.read_csv(w/'positions.csv.gz').set_index('id')
    z=timed(raw,ex)
    g=Gravity(55300.,59200.)
    records=[];moves=[]
    for j,r in a.iterrows():
        points=d.loc[r.ids.split()]
        x=z[z.objectid.isin(r.ids.split())].copy()
        assert set(x.expnum)==set(map(int,' '.join(points.exposures).split()))
        assert len(x)==points.ndet.sum() and x.measid.is_unique
        def fit(b,s):
            f=Fit(b.mjd,'W84',b.ra,b.dec,b.sig,epoch=r.epoch)
            f.g=g
            return f.solve(s)
        f=fit(x,r[cols].to_numpy(float))
        p=f.predict(x.mjd.to_numpy(),'W84')[0]
        v=vec(*p.T);obs=vec(x.ra,x.dec)
        el=elements(f.state)
        pvalue=chi2.sf(f.chi2,len(x)*2-6)
        row=dict(trial=j,n=len(x),H=r.H,rms=f.rms,p=pvalue,rangeV=np.ptp(x.V),**el)
        parts=[]
        for name,ix in x.groupby('objectid').indices.items():
            i,k=ix[0],ix[-1]
            B=basis(v[i])[:2].T
            displacement=AS*(obs[k]-obs[i])@B
            predicted=AS*(v[k]-v[i])@B
            part=dict(trial=j,id=name,ndet=len(ix),dt=(x.mjd.iloc[k]-x.mjd.iloc[i])*24,
                actual=norm(displacement),predicted=norm(predicted),miss=norm(displacement-predicted),dot=predicted@displacement)
            try:
                u=fit(x[x.objectid!=name],f.state)
                rd,c,_=u.predict(x.mjd.to_numpy()[ix],'W84')
                part['omitted']=max(AS*norm(vec(*rd.T)-obs[ix]))
                part['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,-1].max())
            except (ValueError,np.linalg.LinAlgError):part['omitted']=np.nan
            parts.append(part)
        b=pd.DataFrame(parts)
        row.update(worst=b.miss.max(),reverse=sum(b['dot']<0),omitted=b.omitted.max(skipna=False))
        records.append(row)
        moves+=parts
        if verbose:print(j,len(x),'r H p rms displacement worst hold',np.round([el['r'],r.H,pvalue,f.rms,row['worst'],row['omitted']],4),flush=True)
    return pd.DataFrame(records),pd.DataFrame(moves)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('field',type=int)
    i=p.parse_args().field
    w=work/f'{i:03d}'
    q,m=run(w,all_visits())
    q.to_csv(w/'tests.csv',index=False)
    m.to_csv(w/'motions.csv',index=False)
