"""Review the two crowded field 45 solutions on an independent Galactic stack."""
from plane_repeat import folder,cols,Fit,AS,norm,vec,elements,np,pd,Path,argparse,time
from stripe_deep import analyze
from survey_api import ROOT

labels=['045-1365-196698','045-958-388569']


def get():
    for key in labels:
        w=folder/key
        d=pd.read_csv(w/'input.csv')
        tables=[]
        for n,r in enumerate(d.itertuples()):
            if (ROOT/'halt').exists():return
            try:
                z=analyze(r,'decaps2')
                if len(z):
                    tables.append(z)
                    print(key,r.id,z.sn.round(2).tolist(),'peaks',z.peak.round(2).tolist(),flush=True)
                    pd.concat(tables,ignore_index=True).to_csv(w/'decaps.csv',index=False)
            except Exception as e:
                print('unavailable',key,r.id,str(e)[:120],flush=True)
                if any(str(k) in str(e)[:10] for k in [401,403,429]):return
            time.sleep(12)


if __name__=='__main__':get()
