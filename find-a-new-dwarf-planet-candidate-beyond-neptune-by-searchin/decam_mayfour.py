"""Compare two subtraction templates on the same four science images."""
from decam_maystars import *
from decam_mayarc import archive,old,Fit,elements,individual,solve31,shutil,tempfile
saved=Path('measurements')/'may-motion'
def rebuild(folder):
    delta=offsets(folder)
    q=forecast().sort_values('mid')
    t=q.mid.mean()
    origin=q[['peakra','peakdec']].mean().to_numpy()
    scale=np.array([3600*np.cos(np.deg2rad(origin[1])),3600])
    x,u,z=individual(old/'detail',pd.read_csv(old/'visits.csv'))
    f,r=solve31(x,u,False,'equal')
    paths=[]
    for ref in [853840,0]:
        fixed,moving,scaled,free=analyze(folder,delta,ref)
        center=origin+moving.x/scale
        # Use one observation with a registration floor for each alternative.
        # Never count these two templates or the four frames as independent nights.
        d=pd.concat([r,pd.DataFrame([dict(mjd=t,ra=center[0],dec=center[1],error=.2,code='W84')])])
        g=Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,d.error,epoch=f.epoch,limits=(54800.,61650.)).solve(f.state)
        e=elements(g.state)
        rd,c,_=g.predict(u.mjd.to_numpy(),'W84')
        err=AS*norm(vec(*rd[0])-vec(u.ra.iat[0],u.dec.iat[0]))
        print('template',ref,'gain',2*(fixed.cost-moving.cost),'delta chi',g.chi2-f.chi2,'distance',e['r'],'H',x.V.median()-10*np.log10(e['r']),
              '2014 error',err,'major',np.sqrt(np.linalg.eigvalsh(c)[0,1]))
        paths.append(center)
    print('template shift',norm((paths[1]-paths[0])*scale))
def run(freeze=False):
    if freeze:
        saved.mkdir(exist_ok=True)
        for n in [204183,204184,204185]:
            shutil.copyfile(directory/f'{n}.npz',saved/f'{n}.npz')
            lines=(directory/f'{n}.csv').read_text().splitlines()
            (saved/f'{n}.csv').write_text('\n'.join(line.rstrip() for line in lines)+'\n')
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)
        for name in ['plan.csv','standards.csv','ps1-r0.fits','detail/measure.csv.gz']:
            (p/name).parent.mkdir(exist_ok=True)
            shutil.copyfile(old/name,p/name)
        for k,d in [(204183,saved),(204184,saved),(204185,saved),(204186,old),(853840,archive)]:
            for ext in ['npz','csv']:shutil.copyfile(d/f'{k}.{ext}',p/f'{k}.{ext}')
        rebuild(p)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    run(parser.parse_args().freeze)
