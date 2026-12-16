"""Middle-season motion in mixed SkyMapper and ZTF triples."""
from sky_joint import *
folder=root/'mixed-middle'
def build_middle():
    folder.mkdir(exist_ok=True,parents=True)
    src=Path('middle_pair.cpp').read_text()
    src=src.replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    for old,new in [('1./54.','1./31.'),('1./49.','1./28.'),('1./50)','1./30)'),
                ('dt*87+1.','dt*154+1.'),('dt<1.45','dt<.45'),('dt>120','dt>71'),
                ('1250','1700'),('if(!profile(p[i],a,b,p[l]', 'if(a.m==b.m&&a.m==p[i].m&&a.m==p[l].m)continue;if(!profile(p[i],a,b,p[l]')]:
        assert old in src
        src=src.replace(old,new)
    lib=folder/'bridge.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                  check=True,input=src,text=True)
    f=ct.CDLL(str(lib.resolve())).bridge
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f

if __name__=='__main__':search(fn=build_middle(),folder=folder,edge='middle')
