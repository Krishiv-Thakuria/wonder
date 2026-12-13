"""Download only the uncompressed trajectory members of MoveBench 1.0.0.

Bound each HTTP range and verify the ZIP entry name, length, and release CRC.
No archive paths or code are extracted. Partial downloads are never accepted.
"""
import argparse
import csv
from pathlib import Path
import re
import struct
import subprocess
import time
import zlib

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
URL='https://data.csail.mit.edu/movebench/1.0.0/trajectories.zip'
SPLITS=('dev','test','reserve')

def studies(split):
    with (ROOT/'studies.csv').open() as f:
        return [s for s in csv.DictReader(f) if s['split']==split]

def crc(b):
    return f'{zlib.crc32(b):08x}'

def fetch(s):
    name = s['id']
    assert re.fullmatch('[a-zA-Z0-9_-]+',name),name
    path = DATA/(name+'.csv')
    size = int(s['size'])
    if path.exists() and path.stat().st_size==size and crc(path.read_bytes())==s['crc']:
        return
    member = f'studies/{name}/trajectories.csv'.encode()
    start = int(s['offset'])
    length = 30+len(member)+64+size  # room for variable local fields
    tmp=path.with_suffix('.part')
    try:
        subprocess.run(['curl','--fail','--silent','--show-error','--retry','4',
                        '--connect-timeout','30','--max-time','600','--max-filesize',str(length),
                        '--range',f'{start}-{start+length-1}',URL,'-o',str(tmp)],check=True)
        b=tmp.read_bytes()
        n,x=struct.unpack_from('<HH',b,26)
        if b[:4]!=b'PK\x03\x04' or b[30:30+n]!=member:
            raise ValueError(f'Archive changed at {name}')
        payload=b[30+n+x:30+n+x+size]
        if len(payload)!=size or crc(payload)!=s['crc']:
            raise ValueError(f'Checksum mismatch for {name}')
        tmp.write_bytes(payload)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
    time.sleep(0.5)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('split',nargs='+', choices=SPLITS)
    args=p.parse_args()
    DATA.mkdir(exist_ok=True)
    for fold in args.split:
        rows=sorted(studies(fold),key=lambda r:int(r['size']))
        for i,row in enumerate(rows):
            print(fold,i+1,row['id'],row['size'],flush=True)
            fetch(row)
