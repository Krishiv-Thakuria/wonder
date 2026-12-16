"""Deep g-band reference exposures near the 2016 June 7 sky positions."""
from k2_ground import *
from k2_na6 import alias
candidates=[645441,644302,853842,644892]
def available(n):
    f=earthdir/f'lookup-{n}.json'
    if not f.exists():
        fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument','EXPNUM']
        search=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],['EXPNUM',n-1,n+1]]
        r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':30},
                        json={'outfields':fields,'search':search},timeout=(30,134))
        r.raise_for_status()
        assert isinstance(r.json(),list) and 1<len(r.json())<30
        f.write_bytes(r.content)
    a=pd.DataFrame(json.loads(f.read_bytes())[1:])
    a=a[a.EXPNUM==n].copy()
    assert len(a)
    a['mid']=Time(a.dateobs_center.to_list(),scale='utc',format='isot').mjd
    return a.sort_values('archive_filename')
def static_grid():
    a=pd.read_csv(alias/'decam.csv')
    use=a[a.expnum.isin([547328,547329,547330,547331,547513])]
    y=vec(use.ra,use.dec)
    center=unit(y.mean(axis=0))
    b=basis(center)
    t=np.mgrid[-1:2,-1:2].reshape(2,-1).T
    u=unit(center+(t*[36.,24.])@b[:2]/AS)
    return np.stack(lonlat(u),axis=1)
def plan():
    for n in candidates:
        if stop():return
        a=available(n)
        for r in a.itertuples():
            print(n,r.archive_filename.split('/')[-1],r.exposure,r.proposal,r.md5sum,flush=True)
        time.sleep(35)
def get(n):
    if (earthdir/str(n)/'strips.csv').exists():return
    a=available(n)
    a=a[a.archive_filename.str.contains('_ooi_g_')]
    assert len(a)
    r=a.iloc[-1]
    m=Mosaic(earthdir,r.md5sum)
    m.download()
    extract_strip(r,m,static_grid())
    m.complete()
if __name__=='__main__':
    if '--plan' in sys.argv:plan()
    else:
        for k in sys.argv[1:]:
            if stop():break
            get(int(k))
            time.sleep(150)
