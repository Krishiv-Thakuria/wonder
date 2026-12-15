"""Measure stationary backgrounds near DECam trials in the Galactic plane."""
from survey_api import nsc,ROOT,write
import pandas as pd,hashlib,time
work=ROOT/'decaps'
def get(sql):
    work.mkdir(exist_ok=True)
    p=work/(hashlib.sha256(sql.encode()).hexdigest()[:21]+'.csv.gz')
    if not p.exists():
        if (ROOT/'halt').exists() or (work/'stop').exists():raise RuntimeError('paused')
        s=nsc(sql,timeout=480)
        if len(s)>10000000 or not s.endswith(b'\n') or b'ERROR' in s:raise ValueError(s[:250])
        write(p,s)
    return pd.read_csv(p)
