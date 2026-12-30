"""Match the 2-minute target lists to the Gaia EDR3 white dwarf catalogue."""
import requests
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from common import C, O, fetch

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
MIT = "https://tess.mit.edu/public/target_lists/2m/all_targets_S{:03d}_v1.csv"
FIELDS = "WDJname,GaiaEDR3,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,RPlx,Pwd,Gmag,BP-RP,TeffH,loggH,MassH,RUWE"
SECTORS = list(range(90,110))


def vizier(path, params, field, interval=1):
    # Some archives return HTTP 200 with an error message during outages.
    # Validate the requested header before accepting the cache entry.
    issues=[]
    for host in [VIZ,"https://vizier.idia.ac.za/viz-bin/asu-tsv"]:
        try:
            fetch(path,host,params=params,interval=interval)
            with path.open() as h:
                cols=next((line for line in h if line.strip() and not line.startswith('#')),'')
            if field in cols.strip().split('\t'):
                return path
            path.replace(path.with_suffix('.error'))
            issues.append(f'{host}: missing table')
        except (OSError,requests.RequestException) as exc:
            issues.append(str(exc))
    raise RuntimeError(issues)


def get_catalog():
    path = vizier(C/"wd.tsv", params={"-source":"J/MNRAS/508/3877/maincat", "-out":FIELDS,
                  "-out.max":100000, "Gmag":"<18", "Pwd":">=0.75"},field="WDJname")
    table = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    assert 1000 < len(table) < 100000 and 'WDJname' in table
    wd = table.iloc[2:].copy()
    for col in wd:
        if col in ("WDJname","GaiaEDR3"):
            wd[col] = wd[col].str.strip()
        else:
            wd[col] = pd.to_numeric(wd[col], errors='coerce')
    assert (wd.Pwd >= .75).all() and (wd.Gmag < 18).all()
    return wd.reset_index(drop=True)


def xyz(ra, dec):
    a, b = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(a)*np.cos(b), np.sin(a)*np.cos(b), np.sin(b)])


def target_list(sec):
    f = fetch(C/f"s{sec}.csv", MIT.format(sec))
    return pd.read_csv(f, comment='#').rename(columns={'TICID':'tic'}).assign(sector=sec)


def match(wd, targets):
    # Compare both J2000 and Gaia positions. Require close association, check
    # actual detector positions with proper motion for interesting cases.
    dec = wd.DE_ICRS
    u = xyz(targets.RA,targets.Dec)
    ans=[]
    for dt in [-16,0]:
        stars = xyz(wd.RA_ICRS + dt*wd.pmRA.fillna(0)/3.6e6/np.cos(np.deg2rad(dec)),
                    dec + dt*wd.pmDE.fillna(0)/3.6e6)
        dist, idx = cKDTree(stars).query(u)
        sub = targets.copy()
        sub['sep_arcsec'] = np.rad2deg(dist)*3600
        sub['refyear'] = dt+2016
        ans.append(sub.join(wd.iloc[idx].reset_index(drop=True)))
    d = pd.concat(ans).sort_values('sep_arcsec').drop_duplicates(['tic','sector'])
    return d.loc[(d.sep_arcsec < 2) & ((d.Tmag-d.Gmag).abs()<1.75)].sort_values(['sector','tic'])


if __name__=='__main__':
    wd=get_catalog()
    print("Catalogue", len(wd), flush=True)
    frames=[]
    for sec in SECTORS[::-1]:
        t=target_list(sec)
        frames.append(match(wd,t))
        print(sec,len(frames[-1]),flush=True)
    sample=pd.concat(frames).sort_values(['sector','tic'])
    sample.to_csv(O/"targets.csv",index=False)
    print(sample.describe().loc[['min','50%','max']].to_string())
    print("targets",sample.tic.nunique(),"observations",len(sample))
