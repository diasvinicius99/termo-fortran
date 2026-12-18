!> Nivel 2: ascensao da parcela, nivel de condensacao por levantamento (NCL),
!> nivel de conveccao espontanea (NCE), nivel de equilibrio (NE), CAPE e CIN.
!> Unidades: K, Pa, kg/kg, J/kg. Perfis ordenados da superficie para o topo (p decrescente).
module termo_parcela
  use termo_constantes, only: wp, RD, RV, EPS, CPD, CPV, CPL, KAPPA, LV0, T0
  use termo_umidade, only: pressao_vapor_saturacao, razao_mistura_saturacao, temperatura_virtual
  implicit none
  private
  public :: lambert_w_m1, nivel_condensacao, adiabatica_seca, adiabatica_umida
  public :: perfil_parcela, cape_cin

  real(wp), parameter :: DLNP_MAX = 0.01_wp    !! passo maximo do RK4 em ln p (cerca de 1% de p); ver nivel 5

contains

  !> Ramo k = -1 da funcao W de Lambert, para x em [-1/e, 0), por iteracao de Halley.
  elemental real(wp) function lambert_w_m1(x) result(w)
    real(wp), intent(in) :: x
    real(wp) :: f, ew, q
    integer :: k
    if (x < -exp(-1.0_wp) .or. x >= 0.0_wp) then
      w = ieee_nan()
      return
    end if
    if (x < -0.25_wp) then                    ! serie em torno do ponto de ramificacao
      q = -sqrt(max(0.0_wp, 2.0_wp * (1.0_wp + exp(1.0_wp) * x)))
      w = -1.0_wp + q - q**2 / 3.0_wp
    else                                      ! expansao assintotica para x -> 0-
      w = log(-x) - log(-log(-x))
    end if
    do k = 1, 50
      ew = exp(w)
      f = w * ew - x
      if (abs(f) <= 4.0_wp * epsilon(1.0_wp) * abs(x)) exit
      w = w - f / (ew * (w + 1.0_wp) - (w + 2.0_wp) * f / (2.0_wp * w + 2.0_wp))
    end do
  end function lambert_w_m1

  !> NCL exato de Romps (2017), eq. 22, com o mesmo L(T) linear da es de Ambaum (2020).
  elemental subroutine nivel_condensacao(p, t, td, p_ncl, t_ncl)
    real(wp), intent(in)  :: p, t, td
    real(wp), intent(out) :: p_ncl, t_ncl
    real(wp) :: r, q, cpm, rm, a, b, c, ur
    r = razao_mistura_saturacao(td, p)
    q = r / (1.0_wp + r)                      ! umidade especifica
    cpm = CPD + q * (CPV - CPD)
    rm = RD + q * (RV - RD)
    a = cpm / rm + (CPL - CPV) / RV
    b = -(LV0 + (CPL - CPV) * T0) / (RV * t)
    c = b / a
    ur = pressao_vapor_saturacao(td) / pressao_vapor_saturacao(t)
    t_ncl = c / lambert_w_m1(ur**(1.0_wp / a) * c * exp(c)) * t
    p_ncl = p * (t_ncl / t)**(cpm / rm)
  end subroutine nivel_condensacao

  !> Adiabatica seca (Poisson) a partir de (p0, t0).
  elemental real(wp) function adiabatica_seca(t0, p0, p) result(t)
    real(wp), intent(in) :: t0, p0, p
    t = t0 * (p / p0)**KAPPA
  end function adiabatica_seca

  !> dT/d(ln p) da pseudoadiabatica, na forma usada pelo MetPy (moist_lapse).
  pure real(wp) function dtdlnp(p, t)
    real(wp), intent(in) :: p, t
    real(wp) :: rs
    rs = razao_mistura_saturacao(t, p)
    dtdlnp = (RD * t + LV0 * rs) / (CPD + LV0 * LV0 * rs * EPS / (RD * t * t))
  end function dtdlnp

  !> Pseudoadiabatica de (p0, t0) ate p, por Runge-Kutta de 4a ordem em ln p.
  elemental real(wp) function adiabatica_umida(t0, p0, p) result(t)
    real(wp), intent(in) :: t0, p0, p
    real(wp) :: x, h, x1, k1, k2, k3, k4
    integer :: n, i
    t = t0
    if (p == p0) return
    n = max(1, ceiling(abs(log(p / p0)) / DLNP_MAX))
    h = log(p / p0) / real(n, wp)
    x = log(p0)
    do i = 1, n
      k1 = dtdlnp(exp(x), t)
      k2 = dtdlnp(exp(x + 0.5_wp * h), t + 0.5_wp * h * k1)
      k3 = dtdlnp(exp(x + 0.5_wp * h), t + 0.5_wp * h * k2)
      x1 = x + h
      k4 = dtdlnp(exp(x1), t + h * k3)
      t = t + h * (k1 + 2.0_wp * k2 + 2.0_wp * k3 + k4) / 6.0_wp
      x = x1
    end do
  end function adiabatica_umida

  !> Temperatura da parcela que parte do primeiro nivel: adiabatica nao saturada ate o NCL
  !> e pseudoadiabatica acima.
  !> Padrao: abaixo do NCL usa o expoente do ar umido, Rm/cpm, o mesmo do NCL de Romps (2017),
  !> de modo que a parcela chega ao NCL exatamente com T_ncl.
  !> modo_metpy = .true. reproduz o MetPy 1.7: expoente do ar seco abaixo do NCL e
  !> pseudoadiabatica iniciada na temperatura da adiabatica seca em p_ncl, e nao em T_ncl.
  pure subroutine perfil_parcela(p, t0, td0, tp, p_ncl, t_ncl, modo_metpy)
    real(wp), intent(in)  :: p(:), t0, td0
    real(wp), intent(out) :: tp(size(p)), p_ncl, t_ncl
    logical, intent(in), optional :: modo_metpy
    logical :: metpy
    integer :: k
    real(wp) :: pa, ta, expoente, r, q

    metpy = .false.
    if (present(modo_metpy)) metpy = modo_metpy

    call nivel_condensacao(p(1), t0, td0, p_ncl, t_ncl)
    if (metpy) then
      expoente = KAPPA
    else
      r = razao_mistura_saturacao(td0, p(1))
      q = r / (1.0_wp + r)
      expoente = (RD + q * (RV - RD)) / (CPD + q * (CPV - CPD))
    end if
    pa = p_ncl
    ta = t0 * (p_ncl / p(1))**expoente       ! igual a t_ncl no modo padrao
    do k = 1, size(p)
      if (p(k) >= p_ncl) then
        tp(k) = t0 * (p(k) / p(1))**expoente
      else                                    ! integra de nivel em nivel, sem refazer o caminho
        tp(k) = adiabatica_umida(ta, pa, p(k))
        pa = p(k)
        ta = tp(k)
      end if
    end do
  end subroutine perfil_parcela

  !> CAPE e CIN da parcela de superficie com correcao de temperatura virtual
  !> (Doswell e Rasmussen, 1994). Mesmas convencoes do MetPy (cape_cin): NCE mais baixo,
  !> NE mais alto, integrais Rd * int (Tvp - Tva) d ln p pela regra do trapezio,
  !> com os cruzamentos de sinal inseridos por interpolacao linear em ln p.
  !>
  !> No modo_metpy, o NCL usado para localizar o NCE e o do MetPy (lfc dentro de cape_cin):
  !> calculado com a temperatura VIRTUAL da parcela na superficie, e por isso mais alto que
  !> o NCL verdadeiro. A diferenca so aparece quando o NCE coincide com o NCL (CIN nula).
  pure subroutine cape_cin(p, t, td, cape, cin, p_nce, p_ne, modo_metpy)
    real(wp), intent(in)  :: p(:), t(:), td(:)
    real(wp), intent(out) :: cape, cin, p_nce, p_ne
    logical, intent(in), optional :: modo_metpy
    real(wp) :: tp(size(p)), y(size(p)), rp(size(p)), p_ncl, t_ncl, p_ref, t_ref
    real(wp), allocatable :: x(:), d(:)
    integer :: n, k, m
    logical :: metpy

    metpy = .false.
    if (present(modo_metpy)) metpy = modo_metpy
    n = size(p)
    call perfil_parcela(p, t(1), td(1), tp, p_ncl, t_ncl, metpy)
    where (p > p_ncl)
      rp = razao_mistura_saturacao(td(1), p(1))  ! parcela nao saturada conserva r
    elsewhere
      rp = razao_mistura_saturacao(tp, p)
    end where
    y = temperatura_virtual(tp, rp) - temperatura_virtual(t, razao_mistura_saturacao(td, p))
    p_ref = p_ncl
    if (metpy) call nivel_condensacao(p(1), temperatura_virtual(tp(1), rp(1)), td(1), p_ref, t_ref)

    ! serie (ln p, y) com os cruzamentos de zero acrescentados (a partir do 2o nivel)
    allocate(x(0), d(0))
    x = [x, log(p(1))]
    d = [d, y(1)]
    do k = 2, n
      if (k > 2) then
        if (y(k - 1) * y(k) < 0.0_wp) then
          x = [x, log(p(k - 1)) + (log(p(k)) - log(p(k - 1))) * y(k - 1) / (y(k - 1) - y(k))]
          d = [d, 0.0_wp]
        end if
      end if
      x = [x, log(p(k))]
      d = [d, y(k)]
    end do
    m = size(x)

    ! NCE: primeiro cruzamento negativo -> positivo acima do NCL; se nao houver e a parcela
    ! estiver flutuando acima do NCL, o NCE e o proprio NCL.
    p_nce = ieee_nan()
    do k = 2, m - 1
      if (d(k) == 0.0_wp .and. d(k + 1) > 0.0_wp .and. exp(x(k)) <= p_ref) then
        p_nce = exp(x(k))
        exit
      end if
    end do
    if (p_nce /= p_nce) then
      if (any(y(2:) > 0.0_wp .and. p(2:) <= p_ref)) p_nce = p_ref
    end if
    if (p_nce /= p_nce) then
      cape = 0.0_wp
      cin = 0.0_wp
      p_ne = ieee_nan()
      return
    end if

    ! NE: ultimo cruzamento positivo -> negativo; sem cruzamento, o topo do perfil.
    p_ne = p(n)
    do k = m, 2, -1
      if (d(k) == 0.0_wp .and. d(k - 1) > 0.0_wp) then
        p_ne = exp(x(k))
        exit
      end if
    end do

    cape = RD * trapezio(x, d, log(p_ne), log(p_nce))
    cin = min(0.0_wp, RD * trapezio(x, d, log(p_nce), x(1)))
  end subroutine cape_cin

  !> Integral de d em x (x decrescente) entre os limites a <= x <= b, so com os pontos internos.
  pure real(wp) function trapezio(x, d, a, b) result(s)
    real(wp), intent(in) :: x(:), d(:), a, b
    integer :: k
    real(wp), parameter :: TOL = 1.0e-9_wp
    s = 0.0_wp
    do k = 1, size(x) - 1
      if (x(k) <= b + TOL .and. x(k + 1) >= a - TOL) &
        s = s + 0.5_wp * (d(k) + d(k + 1)) * (x(k) - x(k + 1))
    end do
  end function trapezio

  pure real(wp) function ieee_nan()
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    ieee_nan = ieee_value(1.0_wp, ieee_quiet_nan)
  end function ieee_nan

end module termo_parcela
