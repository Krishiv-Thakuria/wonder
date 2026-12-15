"""Profile the measured rates of motion of DECam Asteroid Database DR2 tracklets."""
from survey_api import ROOT,nsc,write
import pandas as pd,numpy as np
import time
base=ROOT/'dad'

def query(key,sql,timeout=360):
    path=base/(key+'.csv.gz')
    if not path.exists():
        raw=nsc(' '.join(sql.split()),timeout=timeout)
        if not raw.endswith(b'\n') or b'ERROR' in raw:raise ValueError(raw[:120])
        print(key,raw.count(b'\n')-1,'rows',flush=True)
        write(path,raw)
    return pd.read_csv(path)

if __name__=='__main__':
    print(query('rates',"""select floor(rate) as speed,count(*) as total,
                sum(case when mpcid is null then 1 else 0 end) as anonymous,
                sum(case when nobs>=3 then 1 else 0 end) as triples,
                min(rate) as least_rate,max(rate) as greatest_rate from dad_dr2.movgrp
                group by floor(rate) order by speed""").head(20).to_string(index=False),flush=True)
    time.sleep(15)
    print(query('exp','select * from dad_dr2.movexp limit 2').to_string(index=False),flush=True)
