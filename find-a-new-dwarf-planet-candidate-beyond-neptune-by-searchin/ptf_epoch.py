"""Seek moving sources among single-exposure PTF detections."""
from ptf_tap import *
from ptf_select import coordinates
from sky import AS,vec,norm,lonlat
from scipy.spatial import cKDTree

def cone(x,y,r):
    return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x:.7f},{y:.7f},{r:.7f}))"

def data(x,y,r,t0,t1,condition=''):
    return query(f"""SELECT sid,ra,dec,pid,ccdid,nid,fid,obsmjd,qaflags,flags,sextractor,mag_auto,
        magerr_auto,fwhm_image,x_image,y_image,class_star,ismerged FROM ptf_sources
        WHERE {cone(x,y,r)} AND obsmjd BETWEEN {t0:.7f} AND {t1:.7f} {condition}""")

def probe():
    a=data(24.915,-3.857,.025,56230,56280)
    print('count',len(a),a.ismerged.value_counts().to_dict(),flush=True)
    if not len(a):return
    t,i=np.unique(a.obsmjd,return_inverse=True)
    v=coordinates('Eris',t+30/86400.)
    gap=AS*norm(vec(a.ra,a.dec)-v[i])
    a['sep']=gap
    print(a.nid.value_counts().to_dict(),flush=True)
    print(a.sort_values('sep').head(5).round(5).to_string(index=False),flush=True)
    z=query('SELECT ra,dec,nobs,transient_flag,fid,oid FROM ptf_objects WHERE '+cone(24.915,-3.857,.15))
    print('objects',len(z),z.nobs.value_counts().sort_index().head(10).to_dict(),flush=True)
    print('transient',z[z.transient_flag==1].nobs.value_counts().sort_index().head(10).to_dict(),flush=True)

if __name__=='__main__':probe()
