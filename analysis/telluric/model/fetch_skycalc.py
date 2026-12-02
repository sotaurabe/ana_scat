"""ESO SkyCalc（登録不要の Web API）から大気の透過率を取得する。

出典: ESO SkyCalc Sky Model Calculator（Noll et al. 2012; Jones et al. 2013）。
分子吸収は LBLRTM + HITRAN の線リストで計算されている。
サイトは Paranal（SkyCalc で選べる地点）。線の位置は地点に依存しないので、ずれ δ の基準として使える。
深さはエアマスと水蒸気量で変わるが、フィットで倍率 a を自由にして吸収する。

    python fetch_skycalc.py   →  skycalc_trans_airXX_pwvYY.csv（空気中波長 [Å], 透過率）
"""
import json, io, requests
import numpy as np, pandas as pd
from astropy.io import fits

URL = 'https://etimecalret-002.eso.org/observing/etc/api/skycalc'
BASE = dict(airmass=1.0, pwv_mode='pwv', season=0, time=0, pwv=3.5, msolflux=130.0,
            incl_moon='N', moon_sun_sep=90.0, moon_target_sep=45.0, moon_alt=45.0, moon_earth_dist=1.0,
            incl_starlight='N', incl_zodiacal='N', ecl_lon=135.0, ecl_lat=90.0,
            incl_loweratm='N', incl_upperatm='N', incl_airglow='N', incl_therm='N',
            therm_t1=0.0, therm_e1=0.0, therm_t2=0.0, therm_e2=0.0, therm_t3=0.0, therm_e3=0.0,
            vacair='air', wmin=600.0, wmax=800.0, wgrid_mode='fixed_wavelength_step', wdelta=0.002,
            wres=20000, lsf_type='none', lsf_gauss_fwhm=5.0, lsf_boxcar_fwhm=5.0, observatory='paranal')


def fetch(airmass, pwv):
    p = dict(BASE, airmass=airmass, pwv=pwv)
    r = requests.post(URL, data=json.dumps(p), headers={'Content-Type': 'application/json'}, timeout=300)
    j = r.json()
    if j.get('status') != 'success':
        raise RuntimeError(j)
    f = requests.get(j['output']['url'] if 'output' in j else
                     'https://etimecalret-002.eso.org/observing/etc/tmp/' + j['tmpdir'] + '/skytable.fits', timeout=300)
    d = fits.open(io.BytesIO(f.content))[1].data
    df = pd.DataFrame({'lambda_air_A': np.asarray(d['lam'], float) * 10.0, 'trans': np.asarray(d['trans'], float)})
    name = f'skycalc_trans_air{airmass:.2f}_pwv{pwv:.1f}.csv'
    df.to_csv(name, index=False)
    print('saved', name, len(df))
    return df


if __name__ == '__main__':
    fetch(1.0, 10.0)
