"""Gera dados/wrfout_sintetico.nc, um arquivo pequeno com a estrutura de um wrfout
(mesmos nomes, dimensoes e convencoes do WRF-ARW), e as referencias do MetPy para
test/test_nivel4.f90.

Cada uma das 3 x 2 colunas e uma sondagem de Weisman e Klemp (1982) com razao de mistura
maxima diferente. O primeiro nivel do perfil vira o nivel de 2 m (PSFC, T2, Q2) e os demais
viram os niveis de massa. As referencias sao calculadas a partir dos valores gravados
em float32, como o Fortran os le.

Uso (ambiente com metpy, netCDF4 e scipy):  python validacao/gerar_wrfout_sintetico.py
"""
import pathlib

import numpy as np
import netCDF4
import metpy.calc as mc
import metpy.constants as c
from metpy.units import units
from scipy.optimize import brentq

aqui = pathlib.Path(__file__).parent
fonte = (aqui / 'gerar_referencias_nivel2.py').read_text().split('\nfor nome, qv0')[0]
ns = {}
exec(fonte, ns)
sondagem_wk82 = ns['sondagem_wk82']

EPS = c.nounit.epsilon
KAPPA = 2.0 / 7.0
QV0 = np.array([[0.010, 0.012, 0.014], [0.011, 0.013, 0.015]])   # (south_north, west_east)
NY, NX = QV0.shape
ARQ = aqui.parent / 'dados' / 'wrfout_sintetico.nc'

colunas = {}
for j in range(NY):
    for i in range(NX):
        p, t, td = sondagem_wk82(QV0[j, i])
        e = mc.saturation_vapor_pressure(td * units.K).to('Pa').m
        colunas[j, i] = (p, t, EPS * e / (p - e))
NZ = colunas[0, 0][0].size - 1

with netCDF4.Dataset(ARQ, 'w', format='NETCDF4') as nc:
    nc.createDimension('Time', None)
    nc.createDimension('DateStrLen', 19)
    nc.createDimension('west_east', NX)
    nc.createDimension('south_north', NY)
    nc.createDimension('bottom_top', NZ)
    tempo = nc.createVariable('Times', 'S1', ('Time', 'DateStrLen'))
    tempo[0, :] = netCDF4.stringtochar(np.array(['2022-11-30_12:00:00'], dtype='S19'))[0]
    dim2 = ('Time', 'south_north', 'west_east')
    dim3 = ('Time', 'bottom_top', 'south_north', 'west_east')
    v = {n: nc.createVariable(n, 'f4', dim2) for n in ('XLAT', 'XLONG', 'LANDMASK', 'PSFC', 'T2', 'Q2')}
    v.update({n: nc.createVariable(n, 'f4', dim3) for n in ('P', 'PB', 'T', 'QVAPOR')})
    for (j, i), (p, t, r) in colunas.items():
        v['XLAT'][0, j, i] = -27.0 - 0.1 * j
        v['XLONG'][0, j, i] = -49.0 + 0.1 * i
        v['LANDMASK'][0, j, i] = 1.0
        v['PSFC'][0, j, i], v['T2'][0, j, i], v['Q2'][0, j, i] = p[0], t[0], r[0]
        pb = 0.98 * p[1:]                                   # divisao arbitraria entre base e perturbacao
        v['PB'][0, :, j, i] = pb
        v['P'][0, :, j, i] = p[1:] - pb
        v['T'][0, :, j, i] = t[1:] * (1.0e5 / p[1:]) ** KAPPA - 300.0
        v['QVAPOR'][0, :, j, i] = r[1:]


def td_exato(e):
    """Inversao exata de es (Ambaum, 2020), como termo_umidade%ponto_orvalho."""
    f = lambda x: mc.saturation_vapor_pressure(x * units.K).to('Pa').m - e
    return brentq(f, 80.0, 350.0, xtol=1e-13)   # ar muito seco no topo: Td abaixo de 150 K


capes, cins, pws = [], [], []
with netCDF4.Dataset(ARQ) as nc:
    g = lambda n: np.asarray(nc[n][0], dtype=np.float64)
    P, PB, T, QV = g('P'), g('PB'), g('T'), g('QVAPOR')
    PSFC, T2, Q2 = g('PSFC'), g('T2'), g('Q2')
    for j in range(NY):
        for i in range(NX):                                 # mesma ordem do Fortran: i varia primeiro
            pm = P[:, j, i] + PB[:, j, i]
            p = np.concatenate([[PSFC[j, i]], pm])
            t = np.concatenate([[T2[j, i]], (T[:, j, i] + 300.0) * (pm / 1.0e5) ** KAPPA])
            q = np.maximum(np.concatenate([[Q2[j, i]], QV[:, j, i]]), 1e-10)
            td = np.array([td_exato(x) for x in p * q / (EPS + q)])
            P_, T_, TD_ = p * units.Pa, t * units.K, td * units.K
            cape, cin = mc.cape_cin(P_, T_, TD_, mc.parcel_profile(P_, T_[0], TD_[0]))
            capes.append(float(cape.m)); cins.append(float(cin.m))
            pws.append(float(mc.precipitable_water(P_, TD_).to('mm').m))

fmt = lambda a: ', '.join(f'{x!r}_wp' for x in a)
print(f'! {ARQ.name}: {NX} x {NY} colunas, {NZ} niveis de massa')
print(f'  real(wp), parameter :: CAPE_REF(6) = [{fmt(capes)}]')
print(f'  real(wp), parameter :: CIN_REF(6) = [{fmt(cins)}]')
print(f'  real(wp), parameter :: PW_REF(6) = [{fmt(pws)}]')
