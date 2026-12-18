!> Nivel 3: tipo derivado para sondagens, leitura do IGRA2 em colunas fixas e
!> perfil analitico de Weisman e Klemp (1982).
module termo_sondagem
  use termo_constantes, only: wp, G, CPD, KAPPA, EPS, P0, RHO_AGUA
  use termo_umidade, only: razao_mistura, razao_mistura_saturacao, pressao_vapor_saturacao, &
                           ponto_orvalho
  use termo_parcela, only: cape_cin
  implicit none
  private
  public :: sondagem, ler_igra2, sondagem_wk82

  integer, parameter :: AUSENTE = -8888       !! codigos -8888 e -9999 do IGRA2 indicam ausencia

  !> Perfil vertical ordenado da superficie para o topo (p estritamente decrescente).
  type :: sondagem
    character(len=11) :: estacao = ''
    integer :: ano = 0, mes = 0, dia = 0, hora = 0
    real(wp) :: lat = 0.0_wp, lon = 0.0_wp
    real(wp), allocatable :: p(:)    !! pressao [Pa]
    real(wp), allocatable :: t(:)    !! temperatura [K]
    real(wp), allocatable :: td(:)   !! ponto de orvalho [K]
  contains
    procedure :: n_niveis
    procedure :: indices
    procedure :: agua_precipitavel
  end type sondagem

contains

  pure integer function n_niveis(self)
    class(sondagem), intent(in) :: self
    n_niveis = 0
    if (allocated(self%p)) n_niveis = size(self%p)
  end function n_niveis

  !> CAPE e CIN da parcela de superficie (ver termo_parcela%cape_cin).
  pure subroutine indices(self, cape, cin, p_nce, p_ne, modo_metpy)
    class(sondagem), intent(in) :: self
    real(wp), intent(out) :: cape, cin, p_nce, p_ne
    logical, intent(in), optional :: modo_metpy
    call cape_cin(self%p, self%t, self%td, cape, cin, p_nce, p_ne, modo_metpy)
  end subroutine indices

  !> Agua precipitavel [mm]: integral de r dp / (g rho_agua), pela regra do trapezio.
  pure real(wp) function agua_precipitavel(self) result(pw)
    class(sondagem), intent(in) :: self
    real(wp) :: r(size(self%p))
    integer :: k
    r = razao_mistura(pressao_vapor_saturacao(self%td), self%p)
    pw = 0.0_wp
    do k = 1, size(self%p) - 1
      pw = pw + 0.5_wp * (r(k) + r(k + 1)) * (self%p(k) - self%p(k + 1))
    end do
    pw = 1000.0_wp * pw / (G * RHO_AGUA)
  end function agua_precipitavel

  !> Le do arquivo IGRA2 (versao 2, formato de colunas fixas do NCEI) a sondagem da data
  !> pedida. Serve tanto para o arquivo completo da estacao quanto para um trecho extraido.
  !> Ficam so os niveis com pressao, temperatura e depressao do ponto de orvalho validos.
  subroutine ler_igra2(arquivo, ano, mes, dia, hora, s, achou)
    character(*), intent(in) :: arquivo
    integer, intent(in) :: ano, mes, dia, hora
    type(sondagem), intent(out) :: s
    logical, intent(out) :: achou
    character(len=200) :: linha
    character(len=11) :: id
    integer :: u, ios, a, m, d, h, rel, nlev, lat, lon, k, n
    integer :: tipo1, tipo2, etime, press, gph, temp, ur, dpdp
    character(len=1) :: fp, fz, ft
    character(len=8) :: fonte1, fonte2
    integer, allocatable :: pp(:), tt(:), dd(:)
    logical, allocatable :: ok(:)

    achou = .false.
    open(newunit=u, file=arquivo, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
      read(u, '(a)', iostat=ios) linha
      if (ios /= 0) exit
      if (linha(1:1) /= '#') cycle
      read(linha, '(1x,a11,1x,i4,1x,i2,1x,i2,1x,i2,1x,i4,1x,i4,1x,a8,1x,a8,1x,i7,1x,i8)') &
        id, a, m, d, h, rel, nlev, fonte1, fonte2, lat, lon
      if (a /= ano .or. m /= mes .or. d /= dia .or. h /= hora) then
        do k = 1, nlev                       ! pula os niveis de outra data
          read(u, '(a)', iostat=ios)
        end do
        cycle
      end if

      allocate(pp(nlev), tt(nlev), dd(nlev), ok(nlev))
      do k = 1, nlev
        read(u, '(a)') linha
        read(linha, '(i1,i1,1x,i5,1x,i6,a1,i5,a1,i5,a1,i5,1x,i5)') &
          tipo1, tipo2, etime, press, fp, gph, fz, temp, ft, ur, dpdp
        pp(k) = press
        tt(k) = temp
        dd(k) = dpdp
      end do
      ok = pp > 0 .and. tt > AUSENTE .and. dd > AUSENTE
      ! descarta niveis que nao mantem a pressao estritamente decrescente
      n = 0
      do k = 1, nlev
        if (.not. ok(k)) cycle
        if (n > 0) then
          if (pp(k) >= pp(n)) then
            ok(k) = .false.
            cycle
          end if
        end if
        n = k
      end do

      s%estacao = id
      s%ano = a; s%mes = m; s%dia = d; s%hora = h
      s%lat = lat / 1.0e4_wp
      s%lon = lon / 1.0e4_wp
      s%p = real(pack(pp, ok), wp)                         ! realocacao automatica (F2003)
      s%t = real(pack(tt, ok), wp) / 10.0_wp + 273.15_wp
      s%td = s%t - real(pack(dd, ok), wp) / 10.0_wp
      achou = .true.
      exit
    end do
    close(u)
  end subroutine ler_igra2

  !> Sondagem analitica de Weisman e Klemp (1982): theta(z) e umidade relativa(z), razao de
  !> mistura limitada a qv0, pressao por integracao hidrostatica da funcao de Exner
  !> (preditor-corretor). Mesmo algoritmo de validacao/gerar_referencias_nivel2.py; o ponto
  !> de orvalho, porem, vem da inversao exata de es (termo_umidade%ponto_orvalho).
  pure function sondagem_wk82(qv0, dz, ztopo, psup) result(s)
    real(wp), intent(in) :: qv0
    real(wp), intent(in), optional :: dz, ztopo, psup
    type(sondagem) :: s
    real(wp), parameter :: TH0 = 300.0_wp, THTR = 343.0_wp, TTR = 213.0_wp, ZTR = 12000.0_wp
    real(wp) :: passo, topo, p_sup, thv0, thv1, pred, rk
    real(wp), allocatable :: z(:), th(:), ur(:), pex(:), r(:)
    integer :: n, k, it

    passo = 250.0_wp; topo = 16000.0_wp; p_sup = 1.0e5_wp
    if (present(dz)) passo = dz
    if (present(ztopo)) topo = ztopo
    if (present(psup)) p_sup = psup

    n = nint(topo / passo) + 1
    z = [(real(k - 1, wp) * passo, k = 1, n)]                ! construtor de array implicito
    allocate(th(n), ur(n))     ! dentro de where nao ha realocacao automatica: alocar antes
    where (z <= ZTR)
      th = TH0 + (THTR - TH0) * (z / ZTR)**1.25_wp
      ur = 1.0_wp - 0.75_wp * (z / ZTR)**1.25_wp
    elsewhere
      th = THTR * exp(G * (z - ZTR) / (CPD * TTR))
      ur = 0.25_wp
    end where
    allocate(pex(n), r(n))
    pex(1) = (p_sup / P0)**KAPPA
    r(1) = razao(1, pex(1))
    do k = 2, n
      thv0 = th(k - 1) * (1.0_wp + r(k - 1) / EPS) / (1.0_wp + r(k - 1))
      pred = pex(k - 1) - G * passo / (CPD * thv0)
      do it = 1, 3
        rk = razao(k, pred)
        thv1 = th(k) * (1.0_wp + rk / EPS) / (1.0_wp + rk)
        pred = pex(k - 1) - G * passo / CPD * 0.5_wp * (1.0_wp / thv0 + 1.0_wp / thv1)
      end do
      pex(k) = pred
      r(k) = razao(k, pred)
    end do

    s%estacao = 'WK82'
    s%p = P0 * pex**(1.0_wp / KAPPA)
    s%t = th * pex
    s%td = ponto_orvalho(s%p * r / (EPS + r))

  contains

    pure real(wp) function razao(k, pik)
      integer, intent(in) :: k
      real(wp), intent(in) :: pik
      razao = min(ur(k) * razao_mistura_saturacao(th(k) * pik, P0 * pik**(1.0_wp / KAPPA)), qv0)
    end function razao

  end function sondagem_wk82

end module termo_sondagem
