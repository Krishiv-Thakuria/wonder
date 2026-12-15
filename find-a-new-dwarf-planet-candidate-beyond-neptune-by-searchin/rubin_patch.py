"""Extract a window of published DIA detections around a short Rubin arc."""
from rubin_groups import *
from rubin_rate import survey

focus=[170635519557370015,171141192349646964,170587109231428144,171141188635066485,170604719077064851]


def request(x,r=1.15):
    # Retain longer lived associations too. The timing restriction applies
    # to detections, because the moving source could overlap a fixed source.
    sky=region(x.ra,x.dec,r,1,60).split('AND 1=CONTAINS')[1]
    return f"""SELECT d.oid,d.measurement_id,d.ra,d.dec,d.band,d.mjd,l.visit,l.detector,l.psfflux,
        l.psffluxerr,l.isnegative,l.ssobjectid,l.raerr,l.decerr,l.reliability,l.isdipole,l.templateflux
        FROM alerce_tap.object AS o JOIN alerce_tap.detection AS d ON d.oid=o.oid AND d.sid=o.sid
        JOIN alerce_tap.lsst_detection AS l ON d.oid=l.oid AND d.measurement_id=l.measurement_id AND d.sid=l.sid
        WHERE d.sid=1 AND o.sid=1 AND l.psfflux>620 AND l.psfflux>4.9*l.psffluxerr
        AND d.mjd BETWEEN {x.mjd-80:.6f} AND {x.mjd+80:.6f} AND 1=CONTAINS{sky}"""


def region_data(x,r=1.15):
    d=fetch(request(x,r))
    d=d[d.ssobjectid.fillna(0)==0].drop_duplicates('measurement_id').copy()
    if not len(d):return d
    d['utc']=Time(d.mjd.values,format='mjd',scale='tai').utc.mjd
    d['mag']=31.4-2.5*np.log10(d.psfflux)
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    return d


def gather(keys):
    obs=pd.read_csv(base/'motion.csv',dtype={'name':str}).set_index('name')
    for name in keys:
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        x=obs.loc[str(name)]
        try:
            d=region_data(x)
            print(name,'hits',len(d),'days',d.utc.astype(int).nunique(),'same',sum(d.oid==name),flush=True)
            print(d.groupby(d.utc.astype(int)).size().to_dict(),flush=True)
        except Exception as e:
            print('problem',type(e).__name__,str(e)[:165],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(50)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='*',type=int)
    a=p.parse_args()
    gather(a.keys or focus)
