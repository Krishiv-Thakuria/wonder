"""Focused archive checks for candidate fields. Public TAP services only."""
import pandas as pd
from common import C,fetch

GAIA='https://gea.esac.esa.int/tap-server/tap/sync'


def tap(name,q,service=GAIA):
    p=fetch(C/f'tap/{name}.csv',service,params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},interval=3)
    return pd.read_csv(p,dtype={'source_id':str})


def cone(row):
    q=f"""SELECT TOP 100 source_id,ra,dec,pmra,pmdec,parallax,ruwe,
    phot_g_mean_mag,bp_rp,phot_variable_flag,non_single_star
    FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),
    CIRCLE('ICRS',{row.RA_ICRS:.8f},{row.DE_ICRS:.8f},0.03))
    AND phot_g_mean_mag<19 ORDER BY phot_g_mean_mag"""
    return tap(str(row.tic),q)
