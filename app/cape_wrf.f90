!> CAPE, CIN e agua precipitavel em todas as colunas de um wrfout, gravados em NetCDF.
!> Uso: cape_wrf WRFOUT SAIDA.nc [metpy]
!> O terceiro argumento opcional "metpy" usa a parcela do MetPy (ver termo_parcela).
program cape_wrf
  use, intrinsic :: iso_fortran_env, only: int64
  use termo_constantes, only: wp
  use termo_wrf, only: dados_wrf, ler_wrfout, calcular_indices, escrever_indices
  !$ use omp_lib, only: omp_get_max_threads
  implicit none
  character(len=1024) :: entrada, saida, modo
  type(dados_wrf) :: w
  real(wp), allocatable :: cape(:,:), cin(:,:), pw(:,:)
  logical, allocatable :: terra(:,:)
  integer(int64) :: c0, c1, c2, taxa
  integer :: imax(2), nthreads

  if (command_argument_count() < 2) then
    print '(a)', 'uso: cape_wrf WRFOUT SAIDA.nc [metpy]'
    stop 1
  end if
  call get_command_argument(1, entrada)
  call get_command_argument(2, saida)
  modo = ''
  if (command_argument_count() >= 3) call get_command_argument(3, modo)

  nthreads = 1
  !$ nthreads = omp_get_max_threads()   ! linha so compilada com -fopenmp (sentinela !$)
  call system_clock(c0, taxa)
  call ler_wrfout(trim(entrada), w)
  call system_clock(c1)
  call calcular_indices(w, cape, cin, pw, modo_metpy=(trim(modo) == 'metpy'))
  call system_clock(c2)
  call escrever_indices(trim(saida), w, cape, cin, pw)

  terra = w%landmask > 0.5_wp
  imax = maxloc(cape)
  print '(a,a,3(a,i0))', 'wrfout: ', w%tempo, ' | grade ', w%nx, ' x ', w%ny, ' x ', w%nz
  print '(a,f8.2,a,f8.2,a,i0,a)', 'leitura: ', real(c1 - c0, wp) / taxa, ' s | calculo: ', &
    real(c2 - c1, wp) / taxa, ' s | threads: ', nthreads
  print '(a,f8.1,a,f8.3,a,f8.3,a)', 'CAPE maximo: ', maxval(cape), ' J/kg em (', &
    w%lat(imax(1), imax(2)), ', ', w%lon(imax(1), imax(2)), ')'
  print '(a,f8.1,a,f8.1,a)', 'media sobre o continente: CAPE ', &
    sum(cape, mask=terra) / count(terra), ' J/kg | PW ', sum(pw, mask=terra) / count(terra), ' mm'
  print '(a,a)', 'gravado: ', trim(saida)
end program cape_wrf
