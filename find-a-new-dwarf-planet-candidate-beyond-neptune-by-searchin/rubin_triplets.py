"""Triplet hypotheses in independent single-visit Rubin measurements."""
from rubin_stream import *
from fink_search import build,coord


def test(i,f):
    w=stream/f'{i:03d}'
    rec=json.loads((w/'sample.json').read_text())
    d=select(raw(i))
    assert len(d)==rec['kept']
    ready=w/'triples.csv.gz'
    if ready.exists():return
    if len(d)>46000 or rec["visits"]>2000:print('dense',i,len(d),flush=True);return
    d['mjd']=d.utc
    a=coord(d,centers_at(i))
    # Some nights have over 100 measurements assigned to one source.
    # Limit the *seed* phase to two representatives per object and day.
    # Restore the full observation indices for subsequent support tests.
    chosen=np.arange(len(d))
    if i>=2 and i!=3:
        g=d.groupby(['oid',d.utc.astype(int)])
        chosen=np.unique(np.r_[g.head(1).index,g.tail(1).index])
    a=np.ascontiguousarray(a[chosen])
    c=np.zeros(3,dtype='i8')
    start=time.monotonic()
    tmp=w/'work.csv'
    rc=f(a.ctypes.data,len(a),str(tmp).encode(),c.ctypes.data)
    print('tile',i,'kept',len(d),'counts',c.tolist(),'status',rc,'seconds',round(time.monotonic()-start,1),flush=True)
    if rc==0:
        from survey_api import write
        z=pd.read_csv(tmp)
        if len(z):
            h=['i','j','k']
            z[h]=chosen[z[h].values]
        write(ready,z.to_csv(index=False).encode())
        (w/'tested.json').write_text(json.dumps(c.tolist()))

    if tmp.exists():tmp.unlink()


def centers_at(i):return list(centers())[i][:2]


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    end=time.monotonic()+a.minutes*60
    f=build()
    seen=set()
    while True:
        for i,_ in enumerate(centers()):
            w=stream/f'{i:03d}'
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            if i in seen or not (w/'sample.json').exists() or (w/'tested.json').exists():continue
            seen.add(i)
            try:test(i,f)
            except Exception as e:print('error',i,type(e).__name__,str(e)[:100],flush=True)
        if time.monotonic()>end:break
        time.sleep(35)
