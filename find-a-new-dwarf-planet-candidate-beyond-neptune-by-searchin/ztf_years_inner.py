"""Search 34–55 au four-season solutions with the nearer velocity envelope."""
from ztf_oppositions import *
import ztf_oppositions as search
from ztf_pluto import separation
def near(where):
    where.mkdir(exist_ok=True,parents=True)
    source=Path('four_years.cpp').read_text().replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    for old,new in [('1./49.','1./31.'),('1./54.','1./34.'),('double g0=1./maxr,g1=1./minr;', 'double g0=1./55.,g1=1./minr;')]:
        assert old in source
        source=source.replace(old,new)
    so=where/'near.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',so],input=source,text=True,check=True)
    f=ct.CDLL(str(so.resolve())).years4
    f.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]+[ct.c_double]*3
    f.restype=ct.c_int
    return f
def clean(i,d):
    p=reduced(i,d)
    return p[separation(p)>1.5].reset_index(drop=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--begin',type=int,default=0)
    p.add_argument('--end',type=int,default=236)
    p.add_argument('--cap',type=int,default=4800)
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    search.home=root/'year-inner'
    search.build=near
    search.reduced=clean
    search.run(a.begin,a.end,34,a.cap,a.minutes)
