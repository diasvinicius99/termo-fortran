"""Le a sondagem IGRA2 de Florianopolis (BRM00083899, 30/11/2022 12 UTC) com um leitor
independente em Python e calcula as referencias do MetPy usadas em test/test_nivel3.f90.

Formato: IGRA2 data format description (NCEI), colunas fixas.
Uso (ambiente com metpy):  python validacao/gerar_referencias_nivel3.py
"""
import numpy as np
import metpy.calc as mc
from metpy.units import units

ARQUIVO = 'dados/BRM00083899_2022113012.txt'

p, t, td = [], [], []
with open(ARQUIVO) as f:
    cabecalho = f.readline()
    for linha in f:
        press = int(linha[9:15])            # colunas 10-15, Pa
        temp = int(linha[22:27])            # colunas 23-27, decimos de grau C
        dpdp = int(linha[34:39])            # colunas 35-39, decimos de grau C
        if press <= 0 or temp <= -8888 or dpdp <= -8888:
            continue
        p.append(press)
        t.append(temp / 10.0 + 273.15)
        td.append((temp - dpdp) / 10.0 + 273.15)

p, t, td = np.array(p, float), np.array(t), np.array(td)
assert np.all(np.diff(p) < 0), 'pressao deve decrescer estritamente'
print(f'! niveis validos: {p.size} | superficie: p = {float(p[0])!r} Pa, T = {float(t[0])!r} K, Td = {float(td[0])!r} K')
print(f'! topo valido: p = {float(p[-1])!r} Pa')

P, T, TD = p * units.Pa, t * units.K, td * units.K
perfil = mc.parcel_profile(P, T[0], TD[0])
p_ncl, t_ncl = mc.lcl(P[0], T[0], TD[0])
cape, cin = mc.cape_cin(P, T, TD, perfil)
print(f'! NCL: p = {float(p_ncl.to("Pa").m)!r}, T = {float(t_ncl.to("K").m)!r}')
print(f'! CAPE = {float(cape.m)!r} J/kg | CIN = {float(cin.m)!r} J/kg')
print(f'! agua precipitavel = {float(mc.precipitable_water(P, TD).to("mm").m)!r} mm')
