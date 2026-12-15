"""Fetch a horizontal strip from the first SCI plane of public calibrated HST files."""
from pathlib import Path
import json, time, subprocess, sys, concurrent.futures
cache=Path('data')
cache.mkdir(exist_ok=True)
def part(url,a,b):
    raw=subprocess.check_output(['curl','--max-time','240','-fsS','--retry','2','--range',f'{a}-{b-1}',url])
    if len(raw)!=b-a:raise ValueError((url,a,b,len(raw)))
    return raw
def get(r):
    name=r['obs_id']
    path=cache/(name+'.bin')
    if path.exists():return
    kind='flc' if r['instrument_name']=='WFC3/UVIS' else 'flt'
    url=f'https://stpubdata.s3.amazonaws.com/hst/public/{name[:4]}/{name}/{name}_{kind}.fits'
    try:
        h=part(url,0,57600)
        ends=[i for i in range(0,len(h),80) if h[i:i+8]==b'END     ']
        pos=(ends[1]//2880+1)*2880
        cards={h[i:i+8].decode().strip():h[i+10:i+30].decode().strip() for i in range(0,pos,80)}
        assert int(cards['BITPIX'])==-32
        w,n=int(cards['NAXIS1']),int(cards['NAXIS2'])
        y=int(float(cards.get('CRPIX2',n/2)))-1
        lo=max(0,y-110);hi=min(n,y+111)
        raw=part(url,pos+4*w*lo,pos+4*w*hi)
        path.with_suffix('.hdr').write_bytes(h[:pos])
        path.with_suffix('.tmp').write_bytes(raw)
        path.with_suffix('.tmp').rename(path)
        print(name,w,n,lo,hi,flush=True)
    except Exception as e:print('ERROR',name,e,flush=True)
    time.sleep(1)
def rows():
    return [r for r in json.load(open('obs.json'))['data'] if len(r['obs_id'])==9 and r['t_exptime']>0 and r['filters'].startswith('F') and r['instrument_name'] in ('WFC3/UVIS','ACS/HRC','WFC3/IR')]
if __name__=='__main__':
    todo=[r for arg in sys.argv[1:] for r in rows() if arg in (r['target_name'],r['obs_id'],r['proposal_id'],r['target_name']+'/'+r['proposal_id'])]
    with concurrent.futures.ThreadPoolExecutor(3) as ex:list(ex.map(get,todo))
