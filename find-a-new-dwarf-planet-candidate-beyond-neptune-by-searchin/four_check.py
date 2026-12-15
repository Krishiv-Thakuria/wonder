"""Repeat one real Galactic field and the missing-year tests at six distances."""
from four_controls import *
from four_rank import collect
from pathlib import Path
from tempfile import TemporaryDirectory
saved=Path('measurements')
fields_keep=['id','ra','dec','mjd','V','year']
def freeze():
    ex=all_visits().sort_values('mjd').reset_index(drop=True)
    frame=[]
    for area,cap in [('outer',480),('galactic',2200)]:
        q,region=source(area,0,ex)
        a=select(q,cap)
        a[fields_keep].to_csv(saved/f'y4-{area}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
        frame.append(dict(area=area,ra=region[0],dec=region[1],radius=region[2]))
        if area=='outer':
            q.drop_duplicates('mjd').sort_values('mjd')[['mjd','year']].to_csv(saved/'y4-times.csv',index=False)
    pd.DataFrame(frame).to_csv(saved/'y4-centers.csv',index=False)
    a,b=collect(base/'galactic-2200-83')
    a.to_csv(saved/'y4-accounting.csv',index=False)
    (saved/'y4-controls.csv').write_bytes((base/'planted/controls.csv').read_bytes())
def load(name,ending=''):
    return pd.read_csv(saved/f'y4-{name}.csv{ending}',converters={k:float for k in ('mjd','ra','dec','V','radius')})
def verify():
    records=load('accounting')
    assert records.tile.is_unique
    print('plane fields',len(records),records.drop(columns=['tile']).sum().to_dict(),flush=True)
    frame=load('centers').set_index('area')
    with TemporaryDirectory() as tmp:
        w=Path(tmp)
        d=load('galactic','.gz')
        center=tuple(frame.loc['galactic'])
        n,z=scan(build(w),d,center[:2],w/'first.part',83.)
        row=records[records.tile==0].iloc[0]
        np.testing.assert_equal(n,[row[f'count{i}'] for i in range(6)])
        print('real field 0',n.tolist(),flush=True)
        assert len(fitall(d,z,center[:2],station=site,minimum=82.))==row.refined
        center=tuple(frame.loc['outer'])
        times=load('times')
        sample=load('outer','.gz')
        synthetic=simulate(times.mjd.to_numpy(),times.year.to_numpy(),center,16)
        result=exercise(synthetic,sample,center,w/'test')
        ref=load('controls')
        for name in ('distance','sim','seed','refit','match'):
            np.testing.assert_equal(result[name].values,ref[name].values)
        np.testing.assert_allclose(result.err.values,ref.err.values,atol=.004,equal_nan=True)
        print('assigned',len(ref),'refined',sum(ref.refit),'predicted',sum(ref.match),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    verify()
