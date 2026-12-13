"""Public tracking deposits independent of our MoveBench preprocessing."""
import hashlib
import subprocess
import sys
import time
from urllib.parse import quote
from fetch import DATA

FILES={
    'fulmar':(5018578,'Fulmar_trackingData.csv','7773124638da916e70c5bbce1f299b21'),
    'cattle':(18760054,'data.csv','72e8d396bab25a54c472ffcb748108bc'),
    'raptors':(10439090,'Tab.1_Tracking_data.csv','d55eb44e2f63960faa5e250ec59e5b9b'),
    'buffalo':(19627348,'NATMed_GPS tracking and temperature data from water buffalo.xlsx','171b468d03d7ee329aa50ee077bc4580'),
    'gulls':(14534401,'data_CaspianGulls_JFO.csv','ea8d378714b22fd677b38003ee55b67b'),
    'carnivores':(11159169,'cleanGPSdat_shifted_may2024.csv','5ce27ceb0c820013dd1cd0756bfbacc3')
}

def file(key):
    return DATA/('external_'+key+'.'+FILES[key][1].split('.')[-1])

def md5(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'md5').hexdigest()

def download(key):
    id,name,checksum=FILES[key]
    out=file(key)
    if out.exists() and md5(out)==checksum:
        return
    url=f'https://zenodo.org/records/{id}/files/{quote(name)}?download=1'
    tmp=out.with_suffix('.part')
    print('Downloading',key,flush=True)
    for attempt in range(4):
        if tmp.exists() and md5(tmp)==checksum:
            break
        resume=['--continue-at','-'] if tmp.exists() and tmp.stat().st_size else []
        result=subprocess.run(['curl','-fsSL','--retry','3','--max-time','4200',
                               '--max-filesize','700000000',*resume,url,'-o',str(tmp)])
        if result.returncode==0:
            break
        if result.returncode not in (18,28,56) or attempt==3:
            result.check_returncode()
        time.sleep(3)
    if md5(tmp)!=checksum:
        raise ValueError('Checksum mismatch '+key)
    tmp.rename(out)
    time.sleep(3)

if __name__=='__main__':
    DATA.mkdir(exist_ok=True)
    for key in sys.argv[1:] or FILES:
        download(key)
