!> Nivel 1: funcoes termodinamicas elementares (umidade, temperatura virtual e potencial).
!> Todas sao elemental: aceitam escalares ou arrays de qualquer forma.
!> Unidades: temperatura em K, pressao em Pa, razao de mistura em kg/kg.
module termo_umidade
  use termo_constantes, only: wp, RV, EPS, CPV, CPL, KAPPA, LV0, T0, ES0, P0
  implicit none
  private
  public :: calor_latente_vaporizacao, pressao_vapor_saturacao, pressao_vapor_saturacao_bolton
  public :: razao_mistura, razao_mistura_saturacao, temperatura_virtual
  public :: temperatura_potencial, ponto_orvalho

contains

  !> L(T) = L0 - (cpl - cpv)(T - T0), linear em T (lei de Kirchhoff).
  elemental real(wp) function calor_latente_vaporizacao(t) result(lv)
    real(wp), intent(in) :: t
    lv = LV0 - (CPL - CPV) * (t - T0)
  end function calor_latente_vaporizacao

  !> Pressao de vapor de saturacao sobre agua liquida: Ambaum (2020), eq. 13.
  !> Integra Clausius-Clapeyron com L(T) linear, sem ajuste empirico.
  elemental real(wp) function pressao_vapor_saturacao(t) result(es)
    real(wp), intent(in) :: t
    real(wp) :: expoente
    expoente = (CPL - CPV) / RV
    es = ES0 * (T0 / t)**expoente * exp((LV0 / T0 - calor_latente_vaporizacao(t) / t) / RV)
  end function pressao_vapor_saturacao

  !> Formula empirica de Bolton (1980), eq. 10, mantida para comparacao.
  elemental real(wp) function pressao_vapor_saturacao_bolton(t) result(es)
    real(wp), intent(in) :: t
    real(wp) :: tc
    tc = t - 273.15_wp
    es = 611.2_wp * exp(17.67_wp * tc / (tc + 243.5_wp))
  end function pressao_vapor_saturacao_bolton

  !> r = eps e / (p - e)
  elemental real(wp) function razao_mistura(e, p) result(r)
    real(wp), intent(in) :: e, p
    r = EPS * e / (p - e)
  end function razao_mistura

  elemental real(wp) function razao_mistura_saturacao(t, p) result(rs)
    real(wp), intent(in) :: t, p
    rs = razao_mistura(pressao_vapor_saturacao(t), p)
  end function razao_mistura_saturacao

  !> Tv = T (r + eps) / [eps (1 + r)]  (Wallace e Hobbs, 2006, p. 80)
  elemental real(wp) function temperatura_virtual(t, r) result(tv)
    real(wp), intent(in) :: t, r
    tv = t * (r + EPS) / (EPS * (1.0_wp + r))
  end function temperatura_virtual

  !> Equacao de Poisson: theta = T (p0/p)^(Rd/cp)
  elemental real(wp) function temperatura_potencial(t, p) result(theta)
    real(wp), intent(in) :: t, p
    theta = t * (P0 / p)**KAPPA
  end function temperatura_potencial

  !> Ponto de orvalho: raiz de es(Td) - e = 0 por Newton, partindo da inversa de Bolton.
  !> Usa a derivada de Clausius-Clapeyron, des/dT = L es / (Rv T^2).
  elemental real(wp) function ponto_orvalho(e) result(td)
    real(wp), intent(in) :: e
    real(wp) :: x, f, dfdt
    integer :: k
    x = log(e / 611.2_wp)
    td = 273.15_wp + 243.5_wp * x / (17.67_wp - x)
    do k = 1, 20
      f = pressao_vapor_saturacao(td) - e
      dfdt = calor_latente_vaporizacao(td) * pressao_vapor_saturacao(td) / (RV * td**2)
      td = td - f / dfdt
      if (abs(f) < 1.0e-10_wp * e) exit
    end do
  end function ponto_orvalho

end module termo_umidade
