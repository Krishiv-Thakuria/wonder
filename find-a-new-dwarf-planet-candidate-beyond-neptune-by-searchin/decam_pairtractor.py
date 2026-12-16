"""Match the measured locations to DR10-South source models."""
from decam_pairpixels import *
from survey_api import nsc
from sky import AS,vec,norm
def retrieve(d,p):
    columns='brickname,objid,ra,dec,type,shape_r,flux_g,flux_r,flux_i,flux_z,flux_ivar_g,flux_ivar_r,flux_ivar_i,flux_ivar_z,nobs_g,nobs_r,nobs_i,nobs_z'
    clauses=[f'q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},.0015)' for r in d.itertuples()]
    sql='select '+columns+' from ls_dr10.tractor_s where ('+' or '.join(clauses)+') limit 5000'
    if not p.exists():
        assert not (ROOT/'halt').exists()
        b=nsc(sql,timeout=165)
        if not b.startswith(b'brickname,objid') or b.count(b'\n')>=5000:raise ValueError(b[:113])
        p.write_bytes(b)
    return pd.read_csv(p)
def match(d,t):
    h=AS*norm(vec(d.ra,d.dec)[:,None]-vec(t.ra,t.dec))
    z=t.iloc[h.argmin(axis=1)].reset_index(drop=True).copy()
    z['name']=d.name.to_numpy()
    z['sep']=h.min(axis=1)
    for b in 'griz':z[b]=z['flux_'+b]*np.sqrt(z['flux_ivar_'+b])
    print(z[['name','brickname','objid','sep','type','shape_r','g','r','i','z','nobs_g','nobs_z']].round(3).to_string(index=False),flush=True)
    return z
def inspect(i):
    w=work/str(i)
    p=w/'pair-anchors'
    d=anchors(w,all_visits())
    return match(d,retrieve(d,p/'tractor.csv'))
if __name__=='__main__':inspect(1053)
