"""Independent DECam archival checks on NT33, public NOIRLab processed images."""
from megacam import *
import hashlib,sys
choices=['c4d_251027_015311_ooi_i_v1','c4d_240601_095927_ooi_i_v1','c4d_170718_061934_ooi_r_v1','c4d_180903_023857_ooi_r_v1','c4d_251029_012544_ooi_i_v1','c4d_240908_030012_ooi_i_v1']
def rows():
    data={r['Image'].split('.')[0]:r for r in inventory() if r['Telescope/Instrument']=='CTIO-4m/DECam'}
    return [data[name] for name in choices]
def pull(r):
    filename,md5=r['Image'].split()
    assert re.fullmatch('[a-f0-9]{32}',md5) and filename.split('.')[0] in choices
    path=cache/filename
    if path.exists():return
    tmp=path.with_suffix('.part')
    subprocess.run(['curl','-fsSL','--max-time','2100','--max-filesize','550000000','https://astroarchive.noirlab.edu/api/retrieve/'+md5,'-o',str(tmp)],check=True)
    with tmp.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
    tmp.rename(path)
    print('verified',filename,flush=True)
    time.sleep(5)
if __name__=='__main__':
    for r in rows()[:int(sys.argv[1])]:pull(r)
