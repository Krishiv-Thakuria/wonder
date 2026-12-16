"""Compare transferred track positions with DES DR2 coadds and shifted apertures."""
from decam_transferfit import out,stop,AS,norm,vec,pd,np,time
from survey_api import nsc

def query(b,f):
    bands=','.join('mag_auto_'+v+',magerr_auto_'+v for v in 'griz')
    columns='coadd_object_id,ra,dec,extended_class_coadd,'+bands
    clause=' or '.join(f'q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},.0042)' for r in b.itertuples())
    if not f.exists():
        if stop():raise SystemExit
        raw=nsc(f'select {columns} from des_dr2.main where ({clause}) limit 5000',timeout=165)
        if not raw.startswith(b'coadd_object_id,ra,dec') or raw.count(b'\n')>=5000:raise ValueError(raw[:140])
        f.write_bytes(raw)
    return pd.read_csv(f)

def annotate(b,h):
    result=[]
    for shift in (0,-12,12):
        u=vec(b.ra+shift/(3600*np.cos(np.deg2rad(b.dec))),b.dec)
        z=b[['id','ra','dec','V','mjd','coincidence','extended']].copy().reset_index(drop=True)
        z['shift']=shift
        z['in_field']=False
        z['gap']=np.inf
        z['bands']=0
        if len(h):
            gap=AS*norm(u[:,None]-vec(h.ra,h.dec))
            z['gap']=gap.min(axis=1)
            z['in_field']=(AS*norm(vec(b.ra,b.dec)[:,None]-vec(h.ra,h.dec))).min(axis=1)<15
            q=h.iloc[gap.argmin(axis=1)].reset_index(drop=True)
            for k in 'griz':
                z[k]=q['mag_auto_'+k]
                z['bands']+=(z[k].between(5,30)&q['magerr_auto_'+k].between(.00001,.216)).astype(int)
            z['class']=q.extended_class_coadd
            z['object']=q.coadd_object_id.astype(str)
        z['repeat']=(z.gap<.7)&(z.bands>=2)
        result.append(z)
    return pd.concat(result,ignore_index=True)
def run(which):
    p=out/which
    b=pd.read_csv(p/'stations.csv').sort_values('id')
    parts=[]
    for j in range(0,len(b),40):
        f=p/f'des-{j}.csv'
        new=not f.exists()
        x=b.iloc[j:j+40]
        h=query(x,f)
        print(j,len(x),len(h),flush=True)
        parts.append(annotate(x,h))
        if new and j+40<len(b):time.sleep(95)
    a=pd.concat(parts,ignore_index=True)
    a.to_csv(p/'des.csv',index=False)
    print(a.groupby(['shift','coincidence'])[['in_field','repeat']].sum())
    t=pd.read_csv(p/'audit.csv')
    s=a[a['shift']==0].set_index('id')
    t['des_tags']=t.ids.map(lambda h:s.loc[h.split(),'repeat'].sum())
    t['total_tags']=t.ids.map(lambda h:int((s.loc[h.split(),'repeat']|s.loc[h.split(),'coincidence']).sum()))
    t.to_csv(p/'combined.csv',index=False)
    print(pd.crosstab(t.near,t.total_tags))
    return t
if __name__=='__main__':
    import sys
    for key in sys.argv[1:]:run(key)
