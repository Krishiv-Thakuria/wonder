"""A conditional fit to May after subtracting the later DECam reference."""
from decam_mayblend import *
from decam_bulge31 import individual,solve31
from orbit import Fit
from sky import elements
import shutil,tempfile
archive=Path('measurements')/'may-later'
old=Path('measurements')/'may-check'
def test(folder,num=204186,ref=853840):
    m,_=summary(num,ref,folder)
    d=same(num,ref,folder)
    a=resolve(num,ref,folder)
    case=a[(a.model=='free')&(a.radius==10)].iloc[0]
    s=next(chips(num,folder))
    stamp=np.array([[case.fit_x,case.fit_y]])+s.offset
    ra,dec=s.w.all_pix2world(stamp,0)[0]
    mid=forecast().set_index('expnum').loc[num].mid
    x,u,z=individual(old/'detail',pd.read_csv(old/'visits.csv'))
    rmag=m.zp.iat[0]-2.5*np.log10(case['first'])
    print('conditional point',mid,ra,dec,'estimated r',rmag,flush=True)
    rows=[]
    for use in [False,True]:
        for weight in ['equal','formal']:
            f,r=solve31(x,u,use,weight)
            y=pd.concat([r,pd.DataFrame([dict(mjd=mid,ra=ra,dec=dec,error=.20,code='W84')])],ignore_index=True)
            g=Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,y.error,epoch=f.epoch,limits=(54800.,61650.)).solve(f.state)
            e=elements(g.state)
            t=u.mjd.to_numpy()
            pred,c,_=g.predict(t,'W84')
            off=AS*norm(vec(*pred[0])-vec(u.ra.iat[0],u.dec.iat[0]))
            rows.append(dict(in2014=use,weight=weight,chi2=g.chi2,delta=g.chi2-f.chi2,misfit=norm(g.res[-1]),
                 rms=g.rms,year=off,major=np.sqrt(np.linalg.eigvalsh(c)[0,1]),r=e['r'],q=e['q'],H=x.V.median()-10*np.log10(e['r'])))
    h=pd.DataFrame(rows)
    print(h.round(5).to_string(index=False))
    return m,d,a,h
def run(freeze):
    if freeze:
        archive.mkdir(exist_ok=True)
        shutil.copyfile(directory/'853840.npz',archive/'853840.npz')
        lines=(directory/'853840.csv').read_text().splitlines()
        (archive/'853840.csv').write_text('\n'.join(line.rstrip() for line in lines)+'\n')
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)
        for name in ['204186.csv','204186.npz','plan.csv','standards.csv','detail/measure.csv.gz']:
            (p/name).parent.mkdir(exist_ok=True)
            shutil.copyfile(old/name,p/name)
        for name in ['853840.csv','853840.npz']:shutil.copyfile(archive/name,p/name)
        for c,name in zip(test(p),['summary','matched','models','conditional']):
            file=archive/(name+'.csv')
            if freeze:c.to_csv(file,index=False)
            truth=pd.read_csv(file)
            cols=c.select_dtypes(include='number').columns
            np.testing.assert_allclose(c[cols],truth[cols],rtol=1e-4,atol=.002,equal_nan=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    run(ap.parse_args().freeze)
