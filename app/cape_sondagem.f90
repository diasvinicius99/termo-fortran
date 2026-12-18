!> Le uma sondagem IGRA2 e imprime NCL, NCE, NE, CAPE, CIN e agua precipitavel.
!> Uso: fpm run cape_sondagem -- ARQUIVO ANO MES DIA HORA
!> Exemplo: fpm run cape_sondagem -- dados/BRM00083899_2022113012.txt 2022 11 30 12
program cape_sondagem
  use termo_constantes, only: wp
  use termo_parcela, only: nivel_condensacao
  use termo_sondagem, only: sondagem, ler_igra2
  implicit none
  character(len=512) :: arquivo, arg
  integer :: data(4), i
  type(sondagem) :: s
  logical :: achou
  real(wp) :: cape, cin, p_nce, p_ne, p_ncl, t_ncl

  if (command_argument_count() /= 5) then
    print '(a)', 'uso: cape_sondagem ARQUIVO ANO MES DIA HORA'
    stop 1
  end if
  call get_command_argument(1, arquivo)
  do i = 1, 4
    call get_command_argument(i + 1, arg)
    read(arg, *) data(i)
  end do

  call ler_igra2(trim(arquivo), data(1), data(2), data(3), data(4), s, achou)
  if (.not. achou) then
    print '(a,i4.4,3("-",i2.2))', 'sondagem nao encontrada: ', data
    stop 1
  end if

  call nivel_condensacao(s%p(1), s%t(1), s%td(1), p_ncl, t_ncl)
  print '(a,a,a,i4.4,2("-",i2.2),1x,i2.2,a)', 'Estacao ', s%estacao, ' | ', &
    s%ano, s%mes, s%dia, s%hora, ' UTC'
  print '(a,f8.3,a,f9.3,a,i0)', 'lat ', s%lat, ' | lon ', s%lon, ' | niveis validos: ', s%n_niveis()
  print '(a,f7.1,a,f6.1,a,f6.1,a)', 'superficie: ', s%p(1) / 100.0_wp, ' hPa, T = ', &
    s%t(1) - 273.15_wp, ' C, Td = ', s%td(1) - 273.15_wp, ' C'
  print '(a,f7.1,a,f6.1,a)', 'NCL: ', p_ncl / 100.0_wp, ' hPa, ', t_ncl - 273.15_wp, ' C'
  print '(a,f6.1,a)', 'agua precipitavel: ', s%agua_precipitavel(), ' mm'
  print '(a)', '                 CAPE (J/kg)  CIN (J/kg)  NCE (hPa)  NE (hPa)'
  call s%indices(cape, cin, p_nce, p_ne)
  print '(a,f13.1,f12.1,2f11.1)', 'parcela continua', cape, cin, p_nce / 100.0_wp, p_ne / 100.0_wp
  call s%indices(cape, cin, p_nce, p_ne, modo_metpy=.true.)
  print '(a,f13.1,f12.1,2f11.1)', 'modo MetPy      ', cape, cin, p_nce / 100.0_wp, p_ne / 100.0_wp
end program cape_sondagem
