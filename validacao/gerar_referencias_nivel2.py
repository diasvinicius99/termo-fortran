"""Gera as sondagens analiticas de Weisman e Klemp (1982) e os valores de referencia
do MetPy usados em test/test_nivel2.f90.

Uso (ambiente com metpy):  python validacao/gerar_referencias_nivel2.py
"""
import numpy as np
import metpy.calc as mc
import metpy.constants as c
from metpy.units import units

RD, CPD, G, EPS = (c.nounit.Rd, c.nounit.Cp_d, c.nounit.g, c.nounit.epsilon)
KAPPA = RD / CPD


def sondagem_wk82(qv0, dz=250.0, ztopo=16000.0, psup=100000.0):
    """Perfil de Weisman e Klemp (1982): theta(z), UR(z) e razao de mistura limitada a qv0."""
    th0, thtr, ttr, ztr = 300.0, 343.0, 213.0, 12000.0
    z = np.arange(0.0, ztopo + dz, dz)
    theta = np.where(z <= ztr, th0 + (thtr - th0) * (z / ztr) ** 1.25,
                     thtr * np.exp(G * (z - ztr) / (CPD * ttr)))
    ur = np.where(z <= ztr, 1.0 - 0.75 * (z / ztr) ** 1.25, 0.25)
    pi = np.empty_like(z)
    r = np.empty_like(z)
    pi[0] = (psup / 1.0e5) ** KAPPA

    def razao(k, pik):
        t = theta[k] * pik
        p = 1.0e5 * pik ** (1.0 / KAPPA)
        rs = mc.saturation_mixing_ratio(p * units.Pa, t * units.K).m
        return min(ur[k] * rs, qv0)

    r[0] = razao(0, pi[0])
    for k in range(1, z.size):          # integracao hidrostatica em Exner, preditor-corretor
        thv0 = theta[k - 1] * (1 + r[k - 1] / EPS) / (1 + r[k - 1])
        pred = pi[k - 1] - G * dz / (CPD * thv0)
        for _ in range(3):
            rk = razao(k, pred)
            thv1 = theta[k] * (1 + rk / EPS) / (1 + rk)
            pred = pi[k - 1] - G * dz / CPD * 0.5 * (1 / thv0 + 1 / thv1)
        pi[k], r[k] = pred, razao(k, pred)
    p = 1.0e5 * pi ** (1.0 / KAPPA)
    t = theta * pi
    e = p * r / (EPS + r)
    td = mc.dewpoint(e * units.Pa).to('K').m
    return p, t, td


def perfil_consistente(p, t0, td0):
    """Parcela do modo padrao do termo-fortran: expoente Rm/cpm abaixo do NCL e
    pseudoadiabatica (mesma EDO do MetPy) iniciada em T_ncl, integrada com tolerancia 1e-10."""
    from scipy.integrate import solve_ivp
    p_ncl, t_ncl = mc.lcl(p[0] * units.Pa, t0 * units.K, td0 * units.K)
    p_ncl, t_ncl = p_ncl.to('Pa').m, t_ncl.to('K').m
    r = mc.saturation_mixing_ratio(p[0] * units.Pa, td0 * units.K).m
    q = r / (1 + r)
    expoente = (RD + q * (c.nounit.Rv - RD)) / (CPD + q * (c.nounit.Cp_v - CPD))
    lv = c.nounit.Lv

    def dtdlnp(lnp, y):
        rs = mc.saturation_mixing_ratio(np.exp(lnp) * units.Pa, y[0] * units.K).m
        return [(RD * y[0] + lv * rs) / (CPD + lv * lv * rs * EPS / (RD * y[0] ** 2))]

    tp = t0 * (p / p[0]) ** expoente
    acima = p < p_ncl
    sol = solve_ivp(dtdlnp, (np.log(p_ncl), np.log(p[acima][-1])), [t_ncl],
                    t_eval=np.log(p[acima]), rtol=1e-10, atol=1e-10)
    tp[acima] = sol.y[0]
    return tp


def fmt(nome, a):
    linhas = [', '.join(f'{v:.10f}_wp' for v in a[i:i + 4]) for i in range(0, a.size, 4)]
    corpo = ', &\n       '.join(linhas)
    return f'  real(wp), parameter :: {nome}({a.size}) = [ &\n       {corpo}]'


for nome, qv0 in (('forte', 0.014), ('fraca', 0.011)):
    p, t, td = sondagem_wk82(qv0)
    P, T, TD = p * units.Pa, t * units.K, td * units.K
    perfil = mc.parcel_profile(P, T[0], TD[0])
    p_ncl, t_ncl = mc.lcl(P[0], T[0], TD[0])
    cape, cin = mc.cape_cin(P, T, TD, perfil)
    # NCE e NE com temperatura virtual, como o MetPy faz dentro de cape_cin
    abaixo = P > p_ncl
    r_parcela = np.where(abaixo, mc.saturation_mixing_ratio(P[0], TD[0]),
                         mc.saturation_mixing_ratio(P, perfil))
    tv_amb = mc.virtual_temperature_from_dewpoint(P, T, TD)
    tv_par = mc.virtual_temperature(perfil, r_parcela)
    p_lfc, _ = mc.lfc(P, tv_amb, TD, parcel_temperature_profile=tv_par)
    p_el, _ = mc.el(P, tv_amb, TD, parcel_temperature_profile=tv_par)
    print(f'! ===== sondagem {nome}: qv0 = {qv0}')
    print(fmt(f'p_{nome}', p)); print(fmt(f't_{nome}', t)); print(fmt(f'td_{nome}', td))
    print(f'! perfil da parcela no nivel 40: {float(perfil[40].m)!r}')
    print(f'! NCL: p = {float(p_ncl.to("Pa").m)!r}, T = {float(t_ncl.to("K").m)!r}')
    print(f'! NCE = {float(p_lfc.to("Pa").m)!r} Pa | NE = {float(p_el.to("Pa").m)!r} Pa')
    print(f'! CAPE = {float(cape.m)!r} J/kg | CIN = {float(cin.m)!r} J/kg')
    perfil_c = perfil_consistente(p, t[0], td[0]) * units.K
    cape_c, cin_c = mc.cape_cin(P, T, TD, perfil_c)
    print(f'! padrao: perfil no nivel 40 = {float(perfil_c[40].m)!r} | CAPE = {float(cape_c.m)!r} J/kg | CIN = {float(cin_c.m)!r} J/kg')

# Caso com CIN nula: sondagem forte com a superficie 2 K mais quente
p, t, td = sondagem_wk82(0.014)
t[0] += 2.0
P, T, TD = p * units.Pa, t * units.K, td * units.K
cape, cin = mc.cape_cin(P, T, TD, mc.parcel_profile(P, T[0], TD[0]))
print(f'! forte +2 K: CAPE = {float(cape.m)!r} J/kg | CIN = {float(cin.m)!r} J/kg')
