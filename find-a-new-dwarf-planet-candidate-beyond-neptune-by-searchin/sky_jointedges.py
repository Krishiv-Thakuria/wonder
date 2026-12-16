"""Search mixed-survey triples of observing seasons with the pair on either end."""
from sky_joint import *
folder=root/'mixed-edges'
def build_edges():
    folder.mkdir(exist_ok=True,parents=True)
    src=Path('ztf_sparse.cpp').read_text()
    src=src.replace('#include "middle_pair.cpp"',Path('middle_pair.cpp').read_text())
    src=src.replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    for old,new in [('1./51.','1./30.'),('1./54.','1./31.'),('1./49.','1./28.'),('86+2.','154+2.'),
          ('if(!profile(p[h1]', 'if(a.m==b.m&&a.m==c.m&&a.m==p[k].m)continue;if(!profile(p[h1]')]:
        assert old in src
        src=src.replace(old,new)
    lib=folder/'edges.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                  check=True,input=src,text=True)
    f=ct.CDLL(str(lib.resolve())).edge_pair
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double,ct.c_double,ct.c_double]
    f.restype=ct.c_int
    def wrapper(ptr,n,out,cnt,span):return f(ptr,n,out,cnt,71.,min(2900.,span),.69)
    return wrapper
if __name__=='__main__':search(fn=build_edges(),folder=folder,edge=True)
