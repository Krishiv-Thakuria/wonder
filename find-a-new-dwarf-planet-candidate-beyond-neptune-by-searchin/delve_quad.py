"""Find multi-night tracks in the two DELVE control fields."""
from delve_single import *
from quad_track import visit,Catalog,fit
here=Path('measurements')
def replay(freeze):
    cat=Catalog()
    for i in [0,1]:
        output=here/f'delve-{i}.csv.gz'
        if freeze:
            q=read(i)
            q=q[q.mjd.between(56398,56402)].sort_values(['mjd','id'])
            q.to_csv(output,index=False,compression={'method':'gzip','mtime':0})
        d=pd.read_csv(output)
        n,h,f,o=visit(d,list(fields())[i][:2],cat,minimum=4)
        print('field',i,len(d),d.mjd.astype(int).nunique(),d.expnum.nunique(),n,h,len(f))
        if i==0:
            assert len(f)==1
            z=o[0]
            b=pd.read_csv(here/'ND497-matches.csv')
            b=b[b.mid.between(56398.,56402.)].copy().sort_values('mid')
            same=b.merge(z,on='expnum',suffixes=['_n','_d'])
            assert len(same)==len(z)
            diff=AS*norm(vec(same.ra_n,same.dec_n)-vec(same.ra_d,same.dec_d))
            dt=86400*abs(same.mid-same.mjd_d)
            print('common',len(same),'separations',diff.round(4),'times sec',dt.max(),flush=True)
            g=fit(z,45.)
            new=b[~b.expnum.isin(z.expnum)]
            rd,c,_=g.predict(new.mid.to_numpy(),'W84')
            delta=AS*norm(vec(*rd.T)-vec(new.ra,new.dec))
            new=new.assign(separation=delta)
            print('predicted',len(new),'max',max(delta),'new night',new[new.mid>56401].separation.round(4).tolist())
            if freeze:new[['expnum','mid','ra','dec','separation']].to_csv(here/'delve-forecast.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    replay(p.parse_args().freeze)
