"""Audit the seven VST fields, all displaced searches and the closest extra detections."""
from vst_coincidence import *
from ztf_extra import offsets as grid
from pathlib import Path
import json

tiles=[6381,6382,6383,15454,532,533,534]
saved=Path('measurements')

def archive():
    tables={}
    def add(tag,k,d):
        tables.setdefault(tag,[]).append(d.assign(field=k))
    for k in tiles:
        w=base/f'field{k}'
        a=pd.DataFrame([json.loads((w/'years.json').read_text())])
        add('counts',k,a)
        for name in ['orbits','positions','files','fixed']:
            add(name,k,pd.read_csv(w/f'years-{name}.csv'))
        h=pd.read_csv(w/'years-other.csv.gz')
        # Preserve the best additional visit per control and fit, plus
        # every hit within two arcsec. Filter on magnitude before ranking.
        h=h[abs(h.delta)<1.25].sort_values('sep')
        z=h[(h.sep<2.)|~h.duplicated(['case','ctrl'])]
        add('trials',k,z)
        if k in [532,6383]:
            add('fifth',k,pd.read_csv(w/'close.csv'))
            add('light',k,pd.read_csv(w/('close-deep.csv' if k==532 else 'fifth-deep.csv')))
    for tag,parts in tables.items():
        v=pd.concat(parts,ignore_index=True)
        if tag=='files':v=v.drop_duplicates('dp_id').drop(columns='field')
        v.to_csv(saved/f'vst-years-{tag}.csv',index=False)

def read(tag):
    return pd.read_csv(saved/f'vst-years-{tag}.csv')

def validate(allfits=False):
    stats=read('counts')
    files=read('files')
    f=read('orbits')
    obs=read('positions')
    fixed=read('fixed')
    trials=read('trials')
    u=read('fifth')
    g=read('light')
    print('fields',len(stats),'unique lists',len(files),'measurements',files.n.sum())
    print('search',stats.drop(columns='field').sum().to_dict(),'three seasons',sum(f.seasons>=3),
          'cases with near repeats',len(fixed.drop_duplicates(['field','case'])))
    assert files.dp_id.is_unique and files.sha.is_unique and len(f)==stats.accepted.sum() and len(obs)==4*len(f)
    assert f.groupby('field').size().equals(stats.set_index('field').accepted.sort_index())
    print('offsets',grid.tolist(),flush=True)
    for radius in [.8,2.]:
        a=trials[trials.sep<radius]
        counts=a.drop_duplicates(['field','case','ctrl']).groupby('ctrl').size().reindex(range(len(grid)),fill_value=0).values
        print('within',radius,counts,'shift average',np.mean(counts[1:]),'at least center',sum(counts[1:]>=counts[0]))
    hits=trials[(trials.ctrl==0)&(trials.sep<.8)]
    assert len(hits)==4
    for k,r in f.iterrows():
        label=int(r.field),int(r.case)
        h=hits[(hits.field==r.field)&(hits.case==r.case)]
        d=obs[(obs.field==r.field)&(obs.case==r.case)]
        assert set(r.ids.split())==set(d.id)
        if not (len(h) or allfits):continue
        fit=Fit(d.mjd,site,d.ra,d.dec,.22,epoch=r.epoch,limits=(55000.,61200.)).solve(r[cols].values.astype(float))
        assert abs(fit.rms-r.rms)<.001
        if not len(h):continue
        b=u[(u.field==r.field)&(u.case==r.case)].reset_index(drop=True)
        extra=b[~b.id.isin(d.id)]
        assert len(extra)==1 and extra.id.iloc[0]==h.id.iloc[0]
        xy=fit.predict(extra.mjd.values,site)[0]
        gap=AS*norm(vec(*xy.T)-vec(extra.ra,extra.dec))[0]
        print('field,case',label,'four RMS',round(fit.rms,4),'held',round(gap,4),'fifth',extra.id.iloc[0],flush=True)
        assert abs(gap-h.sep.iloc[0])<.005
        v=solve_five(b,r)
        e=elements(v.state)
        print('state',label,'r',round(e['r'],2),'Hproxy',round(b.V.median()-10*np.log10(e['r']),2),'years',np.ptp(b.mjd)/365.25)
        bright=g[(g.id.isin(b.id))&(g.sn>5)&(g.sep<.7)]
        if len(bright):print('DR10 stationary peaks',bright.id.unique(),flush=True)
    x=u[u.field==532]
    print('common detections',x.id.value_counts()[lambda s:s>=2].to_dict(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    opt=p.parse_args()
    if opt.freeze:archive()
    validate(opt.all)
