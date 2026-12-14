"""Anonymous NOIRLab Astro Data Lab SQL single-exposure queries."""
import requests, gzip
from sky import DATA

ROOT=DATA/'epoch'
def nsc(sql,timeout=270):
    # The documented guest identity in astro-datalab authClient. No login.
    param={'sql':sql,'ofmt':'csv','out':'None','async':'False','drop':'False','profile':'default'}
    r=requests.get('https://datalab.noirlab.edu/query/query',params=param,
                   headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'},timeout=(30,timeout))
    r.raise_for_status()
    if not r.content or r.text.startswith(('Error','<')):
        raise ValueError('query returned no table '+r.text[:150])
    return r.content

def write(dest,data):
    dest.parent.mkdir(parents=True,exist_ok=True)
    tmp=dest.with_suffix('.part')
    with gzip.open(tmp,'wb',compresslevel=3) as f:
        f.write(data)
    tmp.replace(dest)

def object_query(ra,dec,radius):
    """Target single-detection NSC objects, bypassing track and alert associations."""
    sql=f"""select id,ra,dec,mjd,raerr,decerr,ndet,deltamjd,
    least(gmag,rmag,imag,zmag,vrmag) as mag,
    least(gerr,rerr,ierr,zerr,vrerr) as err,asemi,bsemi,fwhm,class_star,flags
    from nsc_dr2.object where q3c_radial_query(ra,dec,{ra:.6f},{dec:.6f},{radius:.6f})
    and ndet=1 and nphot=1 and flags<=3 and
    least(gmag,rmag,imag,zmag,vrmag) between 16.0 and 24.3
    and least(gerr,rerr,ierr,zerr,vrerr) between 0.001 and 0.20"""
    return ' '.join(sql.split())

if __name__=='__main__':
    from fetch import sources
    import subprocess
    ROOT.mkdir(exist_ok=True,parents=True)
    for name in ['ObsCodes.html','de440s.bsp','Distant.txt']:
        path=DATA/name
        if path.exists():continue
        tmp=path.with_suffix('.part')
        subprocess.run(['curl','-fLSs','--retry','2','--max-time','600',sources[name],
                        '-o',str(tmp)],check=True)
        tmp.replace(path)
