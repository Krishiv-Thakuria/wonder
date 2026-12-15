"""Finish the fourth-night test for large batches after the orbit stage."""
from rubin_four import check,base,argparse,time,ROOT,pd
from dad_validate import extend


def expand(name,minutes):
    w=base/name
    end=time.monotonic()+minutes*60
    path=w/'accepted.csv.gz'
    while not path.exists():
        if time.monotonic()>=end or (ROOT/'halt').exists():raise SystemExit('no finished fits')
        time.sleep(16)
    time.sleep(5)
    z=pd.read_csv(path)
    if len(z)<23000 and not (w/'extra.csv').exists():raise SystemExit('use rubin_cross for smaller sets')
    if not (w/'extra.csv').exists():
        a=pd.read_csv(w/'links.csv.gz')
        d=pd.read_csv(w/'sample.csv.gz',dtype={'name':str,'code':str},low_memory=False)
        print(name,'fittings',len(z),'unfiltered',len(a),flush=True)
        extend(w,z,a,d)
    check(w)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    expand(a.name,a.minutes)
