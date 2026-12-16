"""Check screening positions against SkyBoT, with a cone allowing for shutter time."""
from canfind_recover import *
from season_identify import lookup
from types import SimpleNamespace
def live(limit=32):
    p=folder/'prior'
    p.mkdir(exist_ok=True)
    d=pd.read_csv(folder/'projected.csv.gz').set_index('id')
    y=pd.read_csv(folder/'nominal.csv')
    names=[403486,47561,152374,250144,265937,155606,198105,225765,49810,197458,195310]
    ex=all_visits().set_index('expnum')
    for i in list(dict.fromkeys(names+y[(y.snr>10)&~(y.sep<3)&(abs(y.dec)<70)].id.tolist()))[:limit]:
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        t=d.loc[i]
        num=int(t.measid.split('.')[1])
        offset=ex.loc[num].exptime/172800. if num in ex.index else .001
        new=not (p/(str(i)+'.txt')).exists()
        v=lookup(SimpleNamespace(id=str(i),ra=t.ra,dec=t.dec,mjd=t.mjd+offset),p)
        print(i,[s[:180] for s in v.splitlines() if not s.startswith('#') and s.count('|')>=8][:3],flush=True)
        if new:time.sleep(75)
if __name__=='__main__':live()
