"""Name cross-check for the screened stars, using exact Gaia identifiers."""
from heat_data import *
URL='https://simbad.idia.ac.za/simbad/sim-tap/sync'


def request(name,query):
    file=fetch(DIR/(name+'.csv'),URL,params=dict(REQUEST='doQuery',LANG='ADQL',
                FORMAT='csv',QUERY=query),interval=2)
    data=pd.read_csv(file)
    assert 'main_id' in data,file.read_text()[:300]
    return data


def names():
    a=pd.read_csv(OUT/'experiments.csv',dtype={'GaiaEDR3':str})
    rows=[]
    for i,s in enumerate(np.array_split(a.loc[a.matched_to<0,'GaiaEDR3'].to_numpy(),2)):
        ids=','.join("'Gaia DR3 "+j+"'" for j in s)
        q=f"""SELECT ident.id, b.main_id,b.otype,b.sp_type,b.nbref,b.oid
        FROM basic AS b JOIN ident ON b.oid=ident.oidref WHERE ident.id IN ({ids})"""
        rows.append(request(f'ids{i}',q))
    t=pd.concat(rows,ignore_index=True)
    t['GaiaEDR3']=t.id.str.split().str[-1]
    z=a[a.matched_to<0].merge(t,on='GaiaEDR3',how='left')
    z.to_csv(OUT/'names.csv',index=False)
    print(z[['xrow','main_id','otype','sp_type','nbref']].to_string(index=False),flush=True)
    return z





def literature():
    z=pd.read_csv(OUT/'names.csv')
    keys=','.join(str(int(i)) for i in z.oid.dropna().unique())
    d=request('literature',f"""SELECT TOP 1000 b.main_id,b.oid,r.bibcode,r.title
        FROM basic AS b JOIN has_ref AS h ON b.oid=h.oidref
        JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.oid IN ({keys})""")
    d=d.merge(z[['xrow','oid']],on='oid')
    d.to_csv(OUT/'literature.csv',index=False)
    for k,q in d[d.xrow.isin([7828,6305,383,5411,26210,22871,3778,7344])].groupby('xrow'):
        print(k,q.main_id.iloc[0])
        for r in q.itertuples():print(' ',r.bibcode,str(r.title)[:120])
    return d


if __name__=='__main__':
    names()
    literature()
