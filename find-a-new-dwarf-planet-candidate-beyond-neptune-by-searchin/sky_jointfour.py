"""One visit per season across four distinct years of both surveys."""
from sky_joint import *
folder=root/'mixed-four'
def build_years():
    folder.mkdir(exist_ok=True,parents=True)
    src=Path('four_years.cpp').read_text()
    src=src.replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    for a,b in [('1./54.','1./30.'),('1./49.','1./28.'),
                ('if(!profile(a,p[v.j],b,d,','if(a.m==b.m&&a.m==p[v.j].m&&a.m==d.m)continue;if(!profile(a,p[v.j],b,d,')]:
        assert a in src
        src=src.replace(a,b)
    lib=folder/'years.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','-I.','-x','c++','-','-o',lib],
                    check=True,input=src,text=True)
    f=ct.CDLL(str(lib.resolve())).years4
    f.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double,ct.c_double,ct.c_double]
    f.restype=ct.c_int
    return f

if __name__=='__main__':
    f=build_years()
    # Run denser fields last.
    for r in fields().reset_index(drop=True).sort_values('tile',key=lambda x:x.isin([31,50,69])).itertuples():
        if stop():break
        search(r.Index,r.Index+1,fn=f,folder=folder,edge='four')
