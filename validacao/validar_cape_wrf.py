"""Compara, em colunas sorteadas sobre o continente, o CAPE, a CIN e a agua precipitavel
gravados pelo cape_wrf (rodado com o argumento metpy) com o MetPy aplicado as mesmas colunas.

Uso:  python validacao/validar_cape_wrf.py WRFOUT SAIDA_DO_CAPE_WRF.nc [N_COLUNAS]
"""
import sys

import numpy as np
import netCDF4
import metpy.calc as mc
import metpy.constants as c
from metpy.units import units
from scipy.optimize import brentq

EPS = c.nounit.epsilon
KAPPA = 2.0 / 7.0
wrfout, saida = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv) > 3 else 30


def td_exato(e):
    f = lambda x: mc.saturation_vapor_pressure(x * units.K).to('Pa').m - e
    return brentq(f, 80.0, 350.0, xtol=1e-13)   # ar muito seco no topo: Td abaixo de 150 K


with netCDF4.Dataset(wrfout) as nc, netCDF4.Dataset(saida) as ft:
    nc.set_auto_mask(False)
    ft.set_auto_mask(False)
    g = lambda d, v: np.asarray(d[v][0] if d[v].ndim > 2 else d[v][:], dtype=np.float64)
    terra = g(nc, 'LANDMASK') > 0.5
    jj, ii = np.nonzero(terra)
    sorteio = np.random.default_rng(42).choice(jj.size, size=min(n, jj.size), replace=False)
    linhas = []
    for s in sorteio:
        j, i = jj[s], ii[s]
        pm = nc['P'][0, :, j, i].astype(np.float64) + nc['PB'][0, :, j, i].astype(np.float64)
        th = nc['T'][0, :, j, i].astype(np.float64)
        p = np.concatenate([[g(nc, 'PSFC')[j, i]], pm])
        t = np.concatenate([[g(nc, 'T2')[j, i]], (th + 300.0) * (pm / 1.0e5) ** KAPPA])
        q = np.maximum(np.concatenate([[g(nc, 'Q2')[j, i]],
                                       nc['QVAPOR'][0, :, j, i].astype(np.float64)]), 1e-10)
        td = np.array([td_exato(x) for x in p * q / (EPS + q)])
        P, T, TD = p * units.Pa, t * units.K, td * units.K
        cape, cin = mc.cape_cin(P, T, TD, mc.parcel_profile(P, T[0], TD[0]))
        pw = mc.precipitable_water(P, TD).to('mm').m
        linhas.append((j, i, float(cape.m), float(ft['CAPE'][j, i]), float(cin.m),
                       float(ft['CIN'][j, i]), float(pw), float(ft['PW'][j, i])))

print(f'{"j":>4} {"i":>4} {"CAPE MetPy":>11} {"termo":>9} {"CIN MetPy":>10} {"termo":>8} {"PW MetPy":>9} {"termo":>7}')
for j, i, cm, cf, im, iff, pm_, pf in linhas:
    print(f'{j:4d} {i:4d} {cm:11.2f} {cf:9.2f} {im:10.2f} {iff:8.2f} {pm_:9.3f} {pf:7.3f}')
a = np.array(linhas)
print(f'maior diferenca absoluta: CAPE {np.max(np.abs(a[:, 2] - a[:, 3])):.3f} J/kg | '
      f'CIN {np.max(np.abs(a[:, 4] - a[:, 5])):.3f} J/kg | PW {np.max(np.abs(a[:, 6] - a[:, 7])):.4f} mm')
