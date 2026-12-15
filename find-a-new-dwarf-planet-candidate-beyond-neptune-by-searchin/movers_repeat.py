"""Count multi-epoch objects on Sloan positions and nearby control positions."""
from movers_confirm import *
from survey_api import nsc,write
import hashlib


def sample():
    w=folder/'blind'
    d=pd.concat([pd.read_csv(w/(key+'-packets.csv'),dtype={'code':str}) for key in ['local','itf']],ignore_index=True)
    return d[d.code=='645'].drop_duplicates('id').sort_values('id').reset_index(drop=True)


def fetch():
    a=sample()
    w=folder/'blind'
    parts=[]
    for k in range(0,len(a),22):
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        h=a.iloc[k:k+22]
        cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.004)'%(r.ra,r.dec) for r in h.itertuples()]
        sql='select id,ra,dec,ndet,deltamjd,gmag,rmag,imag,zmag from nsc_dr2.object where ndet>=3 and deltamjd>90 and ('+' or '.join(cones)+')'
        p=w/(hashlib.sha256(sql.encode()).hexdigest()[:16]+'.csv.gz')
        if not p.exists():
            raw=nsc(sql)
            if not raw.startswith(b'id,ra,'):raise ValueError(raw[:90])
            write(p,raw)
            time.sleep(21)
        t=pd.read_csv(p)
        parts.append(t)
        print(k,len(t),flush=True)
    z=pd.concat(parts,ignore_index=True).drop_duplicates('id')
    z.to_csv(w/'repeat.csv.gz',index=False)
    return z


def compare(z):
    a=sample()
    tree=cKDTree(vec(z.ra,z.dec))
    d=[]
    for j in (0,6,-6,12,-12):
        sep,idx=tree.query(vec(a.ra,a.dec+j/3600.))
        x=z.iloc[idx].reset_index(drop=True)
        x['sloan']=a.id
        x['shiftdec']=j
        x['sep']=sep*AS
        d.append(x[x.sep<2.0])
    table=pd.concat(d,ignore_index=True)
    print(table[table.sep<.6].groupby('shiftdec').sloan.nunique(),flush=True)
    table.to_csv(folder/'blind'/'persistent.csv',index=False)


if __name__=='__main__':compare(fetch())
