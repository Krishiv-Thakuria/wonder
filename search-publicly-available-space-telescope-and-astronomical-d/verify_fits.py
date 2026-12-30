"""Compare public survey files to the release and check FITS data separately."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
from astropy.io import fits
import time
import numpy as np

ROOT=Path('findings')
CACHE=Path('cache')


def inspect(path):
    # Sum big-endian words from the ORIGINAL FITS bytes including the
    # header, data and block padding. Handle carry at 32 bits.
    buf=path.read_bytes()
    digest=sha256(buf)
    checks=[]
    data=[]
    with fits.open(path,memmap=True) as hd:
        for h in hd:
            info=h.fileinfo()
            start=info['hdrLoc']
            end=info['datLoc']+info['datSpan']
            assert end<=len(buf) and (end-start)%2880==0 and end-start<2**32
            words=np.frombuffer(buf,dtype='>u4',offset=start,count=(end-start)//4)
            total=int(words.sum(dtype=np.uint64))
            while total>0xffffffff:
                total=(total&0xffffffff)+(total>>32)
            checks.append(int(total==0xffffffff) if 'CHECKSUM' in h.header else 2)
            data.append(h.verify_datasum())
    return dict(product=path.name,bytes=len(buf),sha256=digest.hexdigest(),
                checksums=''.join(map(str,checks)),datasums=''.join(map(str,data)))


def run(extra,record):
    with (ROOT/'observations.csv').open() as f:
        items=[CACHE/'lc'/r['product'] for r in csv.DictReader(f)]
    n=len(items)
    if extra:
        items=sorted(set(items).union(*(set((CACHE/tag).glob('*.fits')) for tag in ['lc','tpf','ffi'])))
    start=time.monotonic()
    rows=[]
    for i,path in enumerate(items,1):
        if not path.is_file():raise FileNotFoundError(path)
        row=inspect(path)
        row['kind']=path.parent.name
        rows.append(row)
        if i%500==0:print(i,round(time.monotonic()-start,2),flush=True)
    output=ROOT/'fits_audit.csv'
    if record:
        with output.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    else:
        with output.open() as f:reference={r['product']:r for r in csv.DictReader(f)}
        errors=[r['product'] for r in rows if r['product'] not in reference or
                reference[r['product']]['sha256']!=r['sha256']]
        print('Original survey sample',n,'files. SHA-256 differences or new files',len(errors))
        if errors:print(errors[:10])
    from collections import Counter
    print(Counter((r['kind'],r['checksums'],r['datasums']) for r in rows))
    if not record and errors:raise SystemExit(1)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--extra',action='store_true',help='also inspect the locally cached follow-up products')
    p.add_argument('--record',action='store_true',help='create a new reference table')
    args=p.parse_args()
    run(args.extra,args.record)
