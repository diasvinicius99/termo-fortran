!> Nivel 4: leitura de saidas do WRF (wrfout, NetCDF) e CAPE, CIN e agua precipitavel
!> em cada coluna da grade. A parcela parte do nivel de 2 m (PSFC, T2, Q2), acrescentado
!> abaixo dos niveis de massa do modelo.
module termo_wrf
  use netcdf
  use termo_constantes, only: wp, EPS, KAPPA, P0
  use termo_umidade, only: ponto_orvalho
  use termo_parcela, only: cape_cin
  use termo_sondagem, only: sondagem
  implicit none
  private
  public :: dados_wrf, ler_wrfout, coluna, calcular_indices, escrever_indices

  !> Campos de um instante do wrfout. A ordem dos indices e a inversa da do ncdump:
  !> o Fortran guarda por colunas (column-major), o C e o Python por linhas.
  type :: dados_wrf
    character(len=19) :: tempo = ''
    integer :: nx = 0, ny = 0, nz = 0
    real(wp), allocatable :: lat(:,:), lon(:,:), landmask(:,:)
    real(wp), allocatable :: psfc(:,:), t2(:,:), q2(:,:)
    real(wp), allocatable :: p(:,:,:), t(:,:,:), qv(:,:,:)    !! (nx, ny, nz), nivel 1 = mais baixo
  end type dados_wrf

  real(wp), parameter :: Q_MIN = 1.0e-10_wp   !! piso da razao de mistura (evita log de zero)

contains

  subroutine checar(status, onde)
    integer, intent(in) :: status
    character(*), intent(in) :: onde
    if (status /= nf90_noerr) then
      print '(a)', 'NetCDF, ' // onde // ': ' // trim(nf90_strerror(status))
      error stop 1
    end if
  end subroutine checar

  integer function dimensao(nc, nome)
    integer, intent(in) :: nc
    character(*), intent(in) :: nome
    integer :: id
    call checar(nf90_inq_dimid(nc, nome, id), nome)
    call checar(nf90_inquire_dimension(nc, id, len=dimensao), nome)
  end function dimensao

  subroutine ler_2d(nc, nome, campo, nx, ny)
    integer, intent(in) :: nc, nx, ny
    character(*), intent(in) :: nome
    real(wp), allocatable, intent(out) :: campo(:,:)
    real, allocatable :: tmp(:,:)
    integer :: id
    allocate(tmp(nx, ny))
    call checar(nf90_inq_varid(nc, nome, id), nome)
    call checar(nf90_get_var(nc, id, tmp, start=[1, 1, 1], count=[nx, ny, 1]), nome)
    campo = real(tmp, wp)
  end subroutine ler_2d

  subroutine ler_3d(nc, nome, campo, nx, ny, nz)
    integer, intent(in) :: nc, nx, ny, nz
    character(*), intent(in) :: nome
    real(wp), allocatable, intent(out) :: campo(:,:,:)
    real, allocatable :: tmp(:,:,:)
    integer :: id
    allocate(tmp(nx, ny, nz))
    call checar(nf90_inq_varid(nc, nome, id), nome)
    call checar(nf90_get_var(nc, id, tmp, start=[1, 1, 1, 1], count=[nx, ny, nz, 1]), nome)
    campo = real(tmp, wp)
  end subroutine ler_3d

  !> Le o primeiro instante de um wrfout. Pressao total = P + PB; temperatura a partir da
  !> perturbacao de temperatura potencial (T + 300 K) pela equacao de Poisson.
  subroutine ler_wrfout(arquivo, w)
    character(*), intent(in) :: arquivo
    type(dados_wrf), intent(out) :: w
    integer :: nc, id
    real(wp), allocatable :: pb(:,:,:), th(:,:,:)
    character(len=19) :: tempo(1)

    call checar(nf90_open(arquivo, nf90_nowrite, nc), arquivo)
    w%nx = dimensao(nc, 'west_east')
    w%ny = dimensao(nc, 'south_north')
    w%nz = dimensao(nc, 'bottom_top')
    call checar(nf90_inq_varid(nc, 'Times', id), 'Times')
    call checar(nf90_get_var(nc, id, tempo, start=[1, 1], count=[19, 1]), 'Times')
    w%tempo = tempo(1)
    call ler_2d(nc, 'XLAT', w%lat, w%nx, w%ny)
    call ler_2d(nc, 'XLONG', w%lon, w%nx, w%ny)
    call ler_2d(nc, 'LANDMASK', w%landmask, w%nx, w%ny)
    call ler_2d(nc, 'PSFC', w%psfc, w%nx, w%ny)
    call ler_2d(nc, 'T2', w%t2, w%nx, w%ny)
    call ler_2d(nc, 'Q2', w%q2, w%nx, w%ny)
    call ler_3d(nc, 'P', w%p, w%nx, w%ny, w%nz)
    call ler_3d(nc, 'PB', pb, w%nx, w%ny, w%nz)
    call ler_3d(nc, 'T', th, w%nx, w%ny, w%nz)
    call ler_3d(nc, 'QVAPOR', w%qv, w%nx, w%ny, w%nz)
    call checar(nf90_close(nc), arquivo)
    w%p = w%p + pb
    w%t = (th + 300.0_wp) * (w%p / P0)**KAPPA
  end subroutine ler_wrfout

  !> Perfil da coluna (i, j): nivel de 2 m seguido dos niveis de massa do modelo.
  pure function coluna(w, i, j) result(s)
    type(dados_wrf), intent(in) :: w
    integer, intent(in) :: i, j
    type(sondagem) :: s
    real(wp) :: q(w%nz + 1)
    s%lat = w%lat(i, j)
    s%lon = w%lon(i, j)
    s%p = [w%psfc(i, j), w%p(i, j, :)]
    s%t = [w%t2(i, j), w%t(i, j, :)]
    q = max([w%q2(i, j), w%qv(i, j, :)], Q_MIN)
    s%td = ponto_orvalho(s%p * q / (EPS + q))
  end function coluna

  !> CAPE, CIN [J/kg] e agua precipitavel [mm] em todas as colunas.
  !> Nivel 5: as colunas sao independentes, entao o laco e dividido entre threads com OpenMP.
  !> Sem -fopenmp, as diretivas !$omp sao comentarios e o laco roda em serie.
  subroutine calcular_indices(w, cape, cin, pw, modo_metpy)
    type(dados_wrf), intent(in) :: w
    real(wp), allocatable, intent(out) :: cape(:,:), cin(:,:), pw(:,:)
    logical, intent(in), optional :: modo_metpy
    type(sondagem) :: s
    real(wp) :: p_nce, p_ne
    logical :: metpy
    integer :: i, j
    metpy = .false.
    if (present(modo_metpy)) metpy = modo_metpy
    allocate(cape(w%nx, w%ny), cin(w%nx, w%ny), pw(w%nx, w%ny))
    ! cada thread recebe sua copia de s, p_nce e p_ne; i e j sao privados por serem indices
    ! do laco. schedule(dynamic): o custo varia de coluna para coluna (altura do NCL).
    !$omp parallel do collapse(2) schedule(dynamic, 64) private(s, p_nce, p_ne)
    do j = 1, w%ny
      do i = 1, w%nx
        s = coluna(w, i, j)
        call s%indices(cape(i, j), cin(i, j), p_nce, p_ne, metpy)
        pw(i, j) = s%agua_precipitavel()
      end do
    end do
    !$omp end parallel do
  end subroutine calcular_indices

  !> Grava CAPE, CIN e agua precipitavel em NetCDF, com latitude e longitude do WRF.
  subroutine escrever_indices(arquivo, w, cape, cin, pw)
    character(*), intent(in) :: arquivo
    type(dados_wrf), intent(in) :: w
    real(wp), intent(in) :: cape(:,:), cin(:,:), pw(:,:)
    integer :: nc, dx, dy, vlat, vlon, vcape, vcin, vpw
    call checar(nf90_create(arquivo, nf90_netcdf4, nc), arquivo)
    call checar(nf90_def_dim(nc, 'west_east', w%nx, dx), 'west_east')
    call checar(nf90_def_dim(nc, 'south_north', w%ny, dy), 'south_north')
    call definir('XLAT', 'latitude', 'degree_north', vlat)
    call definir('XLONG', 'longitude', 'degree_east', vlon)
    call definir('CAPE', 'energia potencial convectiva disponivel, parcela de 2 m', 'J kg-1', vcape)
    call definir('CIN', 'inibicao convectiva, parcela de 2 m', 'J kg-1', vcin)
    call definir('PW', 'agua precipitavel', 'mm', vpw)
    call checar(nf90_put_att(nc, nf90_global, 'tempo', w%tempo), 'atributo')
    call checar(nf90_put_att(nc, nf90_global, 'fonte', 'termo-fortran'), 'atributo')
    call checar(nf90_enddef(nc), 'enddef')
    call checar(nf90_put_var(nc, vlat, real(w%lat)), 'XLAT')
    call checar(nf90_put_var(nc, vlon, real(w%lon)), 'XLONG')
    call checar(nf90_put_var(nc, vcape, real(cape)), 'CAPE')
    call checar(nf90_put_var(nc, vcin, real(cin)), 'CIN')
    call checar(nf90_put_var(nc, vpw, real(pw)), 'PW')
    call checar(nf90_close(nc), arquivo)
  contains
    subroutine definir(nome, descricao, unidade, id)
      character(*), intent(in) :: nome, descricao, unidade
      integer, intent(out) :: id
      call checar(nf90_def_var(nc, nome, nf90_float, [dx, dy], id, deflate_level=4), nome)
      call checar(nf90_put_att(nc, id, 'long_name', descricao), nome)
      call checar(nf90_put_att(nc, id, 'units', unidade), nome)
    end subroutine definir
  end subroutine escrever_indices

end module termo_wrf
