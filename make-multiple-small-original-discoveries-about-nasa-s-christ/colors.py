"""Match optical nights to NEOWISE observing visits and stress-test a color reversal."""
from itertools import permutations

from astropy.time import Time
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import members
from irdata import infrared
from seasons import sample
from blink import write_csv

TARGETS=[4877,5249,5106,5645,5988,5360,4165,5809,6055,3952,4511,4451,6716]


def quality(d,mode="base"):
    # Only W1 and W2 are measured after reactivation.
    q=((d.dist<1)&(d.cc_flags=="0000")&(d.moon_masked=="00")&(d.qual_frame>0)&
       (d.qi_fact>=.5)&(d.saa_sep>5)&(d.nb==1)&(d.na==0)&
       (d.w1snr>=10)&(d.w2snr>=10)&(d.w1rchi2<4)&(d.w2rchi2<4))
    if mode=="strict":
        q &= (d.dist<.5)&(d.w1rchi2<3)&(d.w2rchi2<3)
    elif mode=="bestframes":
        q &= (d.qi_fact==1)&(d.qual_frame==10)
    return d[q].copy()


def visits(k,q):
    visits=[]
    for _,p in q.groupby((q.mjd.diff()>25).cumsum()):
        if len(p)<5:
            continue
        t=p.mjd.median()
        date=Time(t,format="mjd").isot[:10]
        item=dict(seq=k,date=date,mjd=t,n_ir=len(p),n_scans=p.scan_id.nunique(),
                  t_span=p.mjd.max()-p.mjd.min(),dist=p.dist.median(),
                  y=int(date[:4])-(int(date[5:7])<7),half="fall" if int(date[5:7])>=7 else "spring")
        for band in ["w1","w2"]:
            x=p[band+"mpro"]
            item.update({band:x.median(),band+"_mad":(x-x.median()).abs().median(),
                         band+"_quoted":p[band+"sigmpro"].median(),band+"_rchi2":p[band+"rchi2"].median()})
        visits.append(item)
    return pd.DataFrame(visits)


def near(h,v,width):
    visits=[]
    for z in v.itertuples(index=False):
        if z.mjd<58300:
            continue
        item=z._asdict()
        for name,b in [("r",2),("g",1)]:
            subset=h[(h.filterid==b)&(abs(h.t-z.mjd)<width)]
            x=subset.mag
            item.update({name:x.median(),"n"+name:len(x),name+"_mad":(x-x.median()).abs().median(),
                         name+"_days":(subset.t-z.mjd).abs().min()})
        visits.append(item)
    return pd.DataFrame(visits)


def rho(x,y):
    if len(x)<3 or len(set(x))<2 or len(set(y))<2:
        return np.nan
    return np.corrcoef(rankdata(x),rankdata(y))[0,1]


def test(pairs,vis="r",ir="w2",minimum=5):
    x=pairs[pairs["n"+vis]>=minimum].sort_values("mjd")
    a,b=x[vis].to_numpy(),x[ir].to_numpy()
    out={"optical":vis,"infrared":ir,"n":len(x),"rho":rho(a,b)}
    if len(x)<5:
        return out
    loo=[rho(np.delete(a,j),np.delete(b,j)) for j in range(len(a))]
    out.update(loo_min=min(loo),loo_max=max(loo))
    for half in ["fall","spring"]:
        q=x[x.half==half]
        out[half]=rho(q[vis],q[ir])
    # Require the full common sequence before testing swaps of whole July years.
    if (len(x)==12 and x.y.tolist()==np.repeat(np.arange(2018,2024),2).tolist()
            and x.half.tolist()==["fall","spring"]*6):
        rr=rankdata(a)
        iranks=rankdata(b).reshape(6,2)
        order=np.array(list(permutations(range(6))))
        shuffle=iranks[order].reshape(-1,12)
        dots=(shuffle-6.5)@(rr-6.5)
        count=int((abs(dots)>=abs(dots[0])-1e-8).sum())
        rolls=np.array([rho(a,np.roll(b,2*i)) for i in range(6)])
        # Annual differences discard a common offset between scan halves.
        out.update(perms=len(order),as_extreme=count,two_sided=count/len(order),
                   shift_tail=(abs(rolls)>=abs(rolls[0])-1e-9).mean(),
                   rho_change=rho(a[2:]-a[:-2],b[2:]-b[:-2]))
    return out


def main():
    h,_=sample()
    m=members()
    audit,allvis,match,tests,stress=[],[],[],[],[]
    for k in TARGETS:
        d=infrared(k)
        q=quality(d)
        v=visits(k,q)
        allvis.extend(v.to_dict("records"))
        f=h[h.seq==k]
        z=near(f,v,28)
        audit.append(dict(seq=k,Mon=m.loc[k,"Mon"],raw=len(d),flag_free=int((d.cc_flags=="0000").sum()),
                          clean=len(q),visits=len(v),since2018=len(z),
                          nr5=int((z.nr>=5).sum()) if len(z) else 0,
                          ng5=int((z.ng>=5).sum()) if len(z) else 0))
        match.extend(z.to_dict("records"))
        if len(z):
            for optical in ["r","g"]:
                for ir in ["w2","w1"]:
                    tests.append(dict(seq=k,**test(z,optical,ir)))
        if k not in [4877,5360]:
            continue
        for mode in ["base","strict","bestframes"]:
            for width in [7,14,21,28,35,42]:
                table=near(f,visits(k,quality(d,mode)),width)
                if not len(table):
                    continue
                for minimum in [1,3,5]:
                    stress.append(dict(seq=k,cuts=mode,halfwidth_d=width,minimum=minimum,
                                       **test(table,minimum=minimum)))
    print(write_csv(audit,"ir_screen").to_string(index=False))
    write_csv(allvis,"ir_visits")
    write_csv(match,"ir_matched")
    t=write_csv(tests,"ir_tests")
    write_csv(stress,"ir_sensitivity")
    print(t[t.n>=5].round(3).to_string(index=False))


if __name__=="__main__":
    main()
