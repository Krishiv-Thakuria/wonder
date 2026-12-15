"""Test each moving-source orbit against full Sloan catalog and older tracklets."""
from movers_links import *
from sky import daily_earth
from all_fourth import catalog
import subprocess


def prepare(w,control):
    s=pd.read_csv(w/'input.csv.gz',low_memory=False)
    t=s.mjd.to_numpy()
    if not (w/'catalog.bin').exists():
        grid=np.arange(48006.,61500.,12.)
        with (w/'catalog.bin').open('wb') as fp:
            np.array([len(s)],dtype='u8').tofile(fp)
            daily_earth()(grid+.0008).tofile(fp)
            np.column_stack([vec(s.ra,s.dec),observer(t,'645'),t]).astype('f8').tofile(fp)
    with (w/'states.bin').open('wb') as fp:
        for a in pd.read_csv(w/'triple.csv.gz',chunksize=24000):
            idx=a[['i','j','k']].values
            hdr=a[cols+['epoch']].to_numpy()
            np.column_stack([hdr,t[idx]]).astype('f8').tofile(fp)
    print('states',(w/'states.bin').stat().st_size//80,'observations',len(s),flush=True)


def match(control,itf):
    w=folder/('controls' if control else 'blind')
    prepare(w,control)
    binary=w/'run'
    subprocess.run(['c++','-O3','-std=c++17','all_fourth.cpp','-o',binary],check=True)
    # The ITF index is geocentric. Leave a margin for site parallax.
    code='itf' if itf else 'local'
    dest=w/(code+'.csv')
    subprocess.run([binary,catalog() if itf else w/'catalog.bin',w/'states.bin',dest,'7' if itf else '2.5','both'],check=True)
    n=close=0
    positions=set()
    seeds=set()
    for z in pd.read_csv(dest,chunksize=80000):
        n+=len(z)
        close+=int(sum(z.sep<1))
        positions.update(z.row)
        seeds.update(z.seed)
    print(code,n,'matches',len(seeds),'orbits',len(positions),'extra positions',close,'within 1 arcsec',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--controls',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    match(a.controls,a.itf)
