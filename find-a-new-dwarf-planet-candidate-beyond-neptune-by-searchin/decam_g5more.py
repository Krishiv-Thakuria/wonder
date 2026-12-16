"""Propagate the 17-position W84 solution through the broader camera log."""
from decam_g5july import *
def allvisits():
    x,r=data()
    f=solve(x,r)
    cache=folder/'mixed'/'w84.json'
    fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument','EXPNUM']
    search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],
            ['ra_center',229.,255.],['dec_center',-23.7,-15.6],['exposure',25.,500.]]
    if stop():raise SystemExit
    if not cache.exists():
        w=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':9000},
                  json={'outfields':fields,'search':search},timeout=(30,155))
        w.raise_for_status()
        if len(w.json())>=9000:raise ValueError('truncated result')
        cache.write_bytes(w.content)
    a=pd.DataFrame(json.loads(cache.read_bytes())[1:]).rename(columns={'ra_center':'ra','dec_center':'dec','EXPNUM':'expnum'})
    a['mid']=Time(a.dateobs_center.to_list(),scale='utc',format='isot').mjd
    a['band']=a.ifilter.str.split().str[0]
    a['file']=a.archive_filename.str.split('/').str[-1]
    a=a.dropna(subset=['band']).sort_values(['expnum','file']).drop_duplicates('expnum',keep='last')
    cols=['expnum','file','md5sum','proposal','ra','dec','exposure','dateobs_center','mid','band']
    v=plan(f,a[cols]).sort_values('mid')
    v['east']=(v.pra-v.ra)*np.cos(np.deg2rad(v.dec))
    v['north']=v.pdec-v.dec
    v.to_csv(dest/'mosaic.csv',index=False)
def replay():
    a=pd.read_csv(dest/'mosaic.csv')
    x,r=data()
    s=solve(x,r)
    b=plan(s,a)
    assert len(b)==len(a) and a.expnum.is_unique
    assert np.max(AS*norm(vec(a.pra,a.pdec)-vec(b.pra,b.pdec)))<.001
    print('forecasts',len(a),'dates',np.floor(a.mid-.6).nunique(),flush=True)
    return b
if __name__=='__main__':
    if '--freeze' in sys.argv:allvisits()
    replay()
