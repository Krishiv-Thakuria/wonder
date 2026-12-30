"""Check star identifiers and the nearest optical neighbors at the target."""
from heat_data import *
from heat_control import STAR


def context():
    tic=fetch(DIR/'tic.tsv',VIZ,params={'-source':'IV/39/tic82','-c':'43.2490369 +9.7366665',
        '-c.rs':'85','-out':'TIC,RAJ2000,DEJ2000,Tmag,Teff,GAIA','-out.add':'_r','-sort':'_r'})
    a=pd.read_csv(tic,sep='\t',comment='#',dtype=str,skipinitialspace=True).iloc[2:]
    assert a.iloc[0].TIC=='387516106' and a.iloc[0].GAIA==STAR
    a.to_csv(FIG/'tic.csv',index=False)
    # Verify the selected row before relying on cached catalog associations.
    d=pd.read_csv(OUT/'experiments.csv',dtype={'GaiaEDR3':str})
    assert d.loc[d.xrow==3778,'GaiaEDR3'].item()==STAR


if __name__=='__main__':context()
