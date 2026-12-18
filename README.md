# termo-fortran

[![testes](https://github.com/diasvinicius99/termo-fortran/actions/workflows/testes.yml/badge.svg)](https://github.com/diasvinicius99/termo-fortran/actions/workflows/testes.yml)

**Português** | [English](#english)

Termodinâmica atmosférica em Fortran moderno, organizada em cinco níveis de complexidade crescente: das funções de umidade ao CAPE calculado em todas as colunas de uma saída do WRF com OpenMP. Cada nível é validado contra o [MetPy](https://unidata.github.io/MetPy/) 1.7.1 com dados analíticos, uma radiossondagem real e uma simulação real do WRF.

A base teórica está no livro *Termodinâmica Atmosférica* do mesmo autor ([doi:10.5281/zenodo.22133025](https://doi.org/10.5281/zenodo.22133025)).

## Níveis

| Nível | Conteúdo | Recursos de Fortran |
|---|---|---|
| 1 | Pressão de vapor de saturação (Ambaum, 2020), razão de mistura, temperatura virtual e potencial, ponto de orvalho por Newton | módulos, `iso_fortran_env`, funções `elemental` |
| 2 | NCL exato (Romps, 2017) com a função W de Lambert, pseudoadiabática por Runge-Kutta de 4ª ordem, CAPE e CIN com temperatura virtual (Doswell e Rasmussen, 1994) | `pure`, argumentos `optional`, iteração de Halley |
| 3 | Leitura de radiossondagens do IGRA2, água precipitável, sondagem analítica de Weisman e Klemp (1982) | tipo derivado com procedimentos ligados, leitura formatada em colunas fixas, `pack`, argumentos de linha de comando |
| 4 | Leitura do `wrfout` e CAPE, CIN e água precipitável em todas as colunas da grade, com saída em NetCDF | netCDF-Fortran, ordem de memória por colunas |
| 5 | Ajuste do passo de integração pelo custo e paralelização do laço das colunas | OpenMP, compilação condicional com `!$` |

## Validação

| Caso | Grandeza | Concordância com o MetPy |
|---|---|---|
| Pressão de vapor de saturação, −20 a 35 °C | es | < 10⁻¹² (relativa) |
| Weisman e Klemp (1982), duas sondagens e uma variante sem CIN | CAPE, CIN | < 0,05 J/kg |
| IGRA2, Florianópolis (83899), 30/11/2022 12 UTC | CAPE, CIN; água precipitável | < 0,05 J/kg; < 10⁻⁹ mm |
| WRF 4.8.0, domínio de 2 km, 30/11/2022 12 UTC, 30 colunas sorteadas | CAPE; CIN | 0,013 J/kg; 0,001 J/kg |

Nas três primeiras linhas estão as tolerâncias impostas pelos testes; na última, a diferença máxima medida por `validacao/validar_cape_wrf.py`. Os valores de referência dos testes foram gerados pelos scripts de `validacao/` e estão escritos nos próprios testes, que rodam sem Python.

### Diferenças em relação ao MetPy

A comparação revelou três inconsistências internas no MetPy 1.7.1, presentes também no ramo principal em dezembro de 2026. O argumento `modo_metpy=.true.` reproduz o MetPy; o modo padrão segue a formulação consistente.

1. `dewpoint` inverte a fórmula de Bolton (1980), enquanto `saturation_vapor_pressure` usa Ambaum (2020). Aqui o ponto de orvalho é a raiz exata de es(Td) = e, por Newton. Reportada no MetPy em [#3976](https://github.com/Unidata/MetPy/issues/3976), com correção proposta em [#4153](https://github.com/Unidata/MetPy/pull/4153).
2. Em `parcel_profile`, o NCL vem de Romps (2017), com as propriedades do ar úmido, mas a ascensão abaixo dele usa o expoente do ar seco e a pseudoadiabática parte da temperatura dessa adiabática seca em p_NCL. A temperatura da parcela salta cerca de 0,03 K no NCL. Aqui a parcela é contínua: o CAPE das sondagens de Weisman e Klemp aumenta 1,2% e 2,8%.
3. Em `cape_cin`, quando o NCE coincide com o NCL, esse NCL é calculado a partir da temperatura virtual da parcela e fica acima do NCL verdadeiro (835 contra 866 hPa no caso de teste). Em 17 de 30 colunas do WRF, todas sem CIN, o CAPE do MetPy ficou de 1,5% a 4% menor.

## Desempenho

Domínio de 2 km do WRF (234 × 270 colunas, 49 níveis), Intel Core i7-14700 (20 núcleos, 28 threads), gfortran 15.2, perfil `release`.

| Versão | Tempo de cálculo | Aceleração |
|---|---|---|
| Nível 4: RK4 com passo 0,002 em ln p, em série | 14,71 s | 1 |
| Nível 5: passo 0,01, em série | 3,87 s | 3,8 |
| Nível 5: OpenMP, 28 threads | 0,19 s | 77 |

| Threads | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|---|---|---|---|---|---|---|---|
| Tempo (s) | 3,86 | 1,96 | 1,00 | 0,52 | 0,35 | 0,26 | 0,19 |
| Aceleração | 1,0 | 2,0 | 3,9 | 7,4 | 11,0 | 14,8 | 20,3 |

O passo maior não altera os resultados de forma mensurável: a diferença máxima no CAPE ficou em 1,2×10⁻⁴ J/kg, abaixo da resolução do float32 da saída. A saída paralela é idêntica bit a bit à serial.

## Uso

Requisitos: gfortran, [fpm](https://fpm.fortran-lang.org) 0.12 ou superior e netCDF-Fortran. Os testes foram feitos com gfortran 13.3 e 15.2. Os scripts de `validacao/` usam Python com MetPy, netCDF4 e SciPy.

    fpm test                                    # niveis 1 a 4
    fpm run comparar_es                         # Ambaum (2020) x Bolton (1980)
    fpm run cape_sondagem -- dados/BRM00083899_2022113012.txt 2022 11 30 12
    OMP_NUM_THREADS=8 fpm run cape_wrf --profile release -- wrfout_d03_AAAA-MM-DD_HH:00:00 indices.nc

O `cape_sondagem` também lê o arquivo completo de uma estação do IGRA2, para qualquer data. O `cape_wrf` aceita `metpy` como terceiro argumento.

## Estrutura

    src/          termo_constantes, termo_umidade, termo_parcela, termo_sondagem, termo_wrf
    app/          comparar_es, cape_sondagem, cape_wrf
    test/         test_nivel1 a test_nivel4
    dados/        sondagem IGRA2 de Florianópolis e wrfout sintético (3 x 2 colunas)
    validacao/    geração das referências do MetPy e validação em wrfout real

## Referências

- Ambaum, M. H. P. (2020). Accurate, simple equation for saturated vapour pressure over water and ice. *Quarterly Journal of the Royal Meteorological Society*, 146, 4252–4258.
- Bolton, D. (1980). The computation of equivalent potential temperature. *Monthly Weather Review*, 108, 1046–1053.
- Doswell, C. A., e Rasmussen, E. N. (1994). The effect of neglecting the virtual temperature correction on CAPE calculations. *Weather and Forecasting*, 9, 625–629.
- Durre, I., Yin, X., Vose, R. S., Applequist, S., e Arnfield, J. (2016). Integrated Global Radiosonde Archive (IGRA), Version 2. NOAA NCEI. [doi:10.7289/V5X63K0Q](https://doi.org/10.7289/V5X63K0Q).
- Romps, D. M. (2017). Exact expression for the lifting condensation level. *Journal of the Atmospheric Sciences*, 74, 3891–3900.
- Weisman, M. L., e Klemp, J. B. (1982). The dependence of numerically simulated convective storms on vertical wind shear and buoyancy. *Monthly Weather Review*, 110, 504–520.

## Licença

MIT.

---

<a id="english"></a>

# termo-fortran (English)

Atmospheric thermodynamics in modern Fortran, organized in five levels of increasing complexity: from moisture functions to CAPE computed over every column of a WRF output with OpenMP. Each level is validated against [MetPy](https://unidata.github.io/MetPy/) 1.7.1 with analytic data, a real radiosonde and a real WRF simulation.

The theory follows the author's textbook *Termodinâmica Atmosférica* ([doi:10.5281/zenodo.22133025](https://doi.org/10.5281/zenodo.22133025), in Portuguese).

## Levels

| Level | Content | Fortran features |
|---|---|---|
| 1 | Saturation vapor pressure (Ambaum, 2020), mixing ratio, virtual and potential temperature, dewpoint by Newton's method | modules, `iso_fortran_env`, `elemental` functions |
| 2 | Exact LCL (Romps, 2017) with the Lambert W function, pseudoadiabat by 4th-order Runge-Kutta, CAPE and CIN with virtual temperature (Doswell and Rasmussen, 1994) | `pure`, `optional` arguments, Halley iteration |
| 3 | IGRA2 radiosonde reader, precipitable water, Weisman and Klemp (1982) analytic sounding | derived type with type-bound procedures, fixed-column formatted input, `pack`, command-line arguments |
| 4 | `wrfout` reader and CAPE, CIN and precipitable water over every grid column, written to NetCDF | netCDF-Fortran, column-major memory order |
| 5 | Cost-driven integration step and parallel column loop | OpenMP, conditional compilation with `!$` |

## Validation

| Case | Quantity | Agreement with MetPy |
|---|---|---|
| Saturation vapor pressure, −20 to 35 °C | es | < 10⁻¹² (relative) |
| Weisman and Klemp (1982), two soundings and a no-CIN variant | CAPE, CIN | < 0.05 J/kg |
| IGRA2, Florianópolis, Brazil (83899), 30 Nov 2022 12 UTC | CAPE, CIN; precipitable water | < 0.05 J/kg; < 10⁻⁹ mm |
| WRF 4.8.0, 2 km domain, 30 Nov 2022 12 UTC, 30 random columns | CAPE; CIN | 0.013 J/kg; 0.001 J/kg |

The first three rows give the tolerances enforced by the tests; the last one gives the maximum difference measured by `validacao/validar_cape_wrf.py`. The test reference values were produced by the scripts in `validacao/` and are hard-coded in the tests, which run without Python.

### Differences from MetPy

The comparison exposed three internal inconsistencies in MetPy 1.7.1, also present on the main branch as of December 2026. The argument `modo_metpy=.true.` reproduces MetPy; the default mode follows the consistent formulation.

1. `dewpoint` inverts the Bolton (1980) formula, while `saturation_vapor_pressure` uses Ambaum (2020). Here the dewpoint is the exact root of es(Td) = e, by Newton's method. Reported in MetPy [#3976](https://github.com/Unidata/MetPy/issues/3976), with a fix proposed in [#4153](https://github.com/Unidata/MetPy/pull/4153).
2. In `parcel_profile`, the LCL comes from Romps (2017), with moist-air properties, but the ascent below it uses the dry-air exponent and the pseudoadiabat starts from that dry adiabat's temperature at p_LCL. The parcel temperature jumps by about 0.03 K at the LCL. Here the parcel is continuous: CAPE for the Weisman and Klemp soundings rises by 1.2% and 2.8%.
3. In `cape_cin`, when the LFC coincides with the LCL, that LCL is computed from the parcel's virtual temperature and lies above the true LCL (835 versus 866 hPa in the test case). In 17 of 30 WRF columns, all without CIN, MetPy's CAPE was 1.5% to 4% lower.

## Performance

WRF 2 km domain (234 × 270 columns, 49 levels), Intel Core i7-14700 (20 cores, 28 threads), gfortran 15.2, `release` profile.

| Version | Compute time | Speedup |
|---|---|---|
| Level 4: RK4 with 0.002 step in ln p, serial | 14.71 s | 1 |
| Level 5: 0.01 step, serial | 3.87 s | 3.8 |
| Level 5: OpenMP, 28 threads | 0.19 s | 77 |

| Threads | 1 | 2 | 4 | 8 | 14 | 20 | 28 |
|---|---|---|---|---|---|---|---|
| Time (s) | 3.86 | 1.96 | 1.00 | 0.52 | 0.35 | 0.26 | 0.19 |
| Speedup | 1.0 | 2.0 | 3.9 | 7.4 | 11.0 | 14.8 | 20.3 |

The larger step has no measurable effect on the results: the maximum CAPE difference was 1.2×10⁻⁴ J/kg, below the float32 resolution of the output. The parallel output is bit-for-bit identical to the serial one.

## Usage

Requirements: gfortran, [fpm](https://fpm.fortran-lang.org) 0.12 or later and netCDF-Fortran. Tested with gfortran 13.3 and 15.2. The scripts in `validacao/` use Python with MetPy, netCDF4 and SciPy.

    fpm test                                    # levels 1 to 4
    fpm run comparar_es                         # Ambaum (2020) vs Bolton (1980)
    fpm run cape_sondagem -- dados/BRM00083899_2022113012.txt 2022 11 30 12
    OMP_NUM_THREADS=8 fpm run cape_wrf --profile release -- wrfout_d03_YYYY-MM-DD_HH:00:00 indices.nc

`cape_sondagem` also reads the full file of an IGRA2 station, for any date. `cape_wrf` accepts `metpy` as a third argument.

## License

MIT.
