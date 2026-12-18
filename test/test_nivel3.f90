!> Testes do nivel 3: leitura do IGRA2 (Florianopolis, 30/11/2022 12 UTC) contra um leitor
!> independente em Python e o MetPy 1.7.1 (validacao/gerar_referencias_nivel3.py), e
!> sondagem de Weisman e Klemp (1982) contra a versao em Python do nivel 2.
!> Executar da raiz do projeto (fpm test), pois o arquivo e lido por caminho relativo.
program test_nivel3
  use termo_constantes, only: wp
  use termo_sondagem, only: sondagem, ler_igra2, sondagem_wk82
  implicit none
  integer :: falhas = 0
  type(sondagem) :: s, wk
  logical :: achou
  real(wp) :: cape, cin, p_nce, p_ne
  character(*), parameter :: ARQ = 'dados/BRM00083899_2022113012.txt'

  call ler_igra2(ARQ, 2022, 11, 30, 12, s, achou)
  call verificar('sondagem encontrada', merge(0.0_wp, 1.0_wp, achou), 0.0_wp)
  call verificar('niveis validos = 43', real(abs(s%n_niveis() - 43), wp), 0.0_wp)
  call verificar('p na superficie (Pa)', abs(s%p(1) - 100700.0_wp), 0.0_wp)
  call verificar('T na superficie (K)', abs(s%t(1) - 295.75_wp), 1.0e-12_wp)
  call verificar('Td na superficie (K)', abs(s%td(1) - 294.75_wp), 1.0e-12_wp)
  call verificar('p no topo valido (Pa)', abs(s%p(43) - 5610.0_wp), 0.0_wp)
  call verificar('latitude', abs(s%lat + 27.6667_wp), 1.0e-12_wp)

  call s%indices(cape, cin, p_nce, p_ne, modo_metpy=.true.)
  call verificar('CAPE, modo MetPy (J/kg)', abs(cape - 1051.3425076947037_wp), 0.05_wp)
  call verificar('CIN, modo MetPy (J/kg)', abs(cin - (-0.11531317848713964_wp)), 0.05_wp)
  call verificar('agua precipitavel (mm)', abs(s%agua_precipitavel() - 51.19769220308232_wp), 1.0e-9_wp)

  call ler_igra2(ARQ, 2022, 11, 30, 0, s, achou)
  call verificar('data ausente nao e encontrada', merge(1.0_wp, 0.0_wp, achou), 0.0_wp)

  ! mesmos p e T da versao em Python (test_nivel2: p_forte(49), p_forte(65), t_forte(25))
  wk = sondagem_wk82(0.014_wp)
  call verificar('WK82: 65 niveis', real(abs(wk%n_niveis() - 65), wp), 0.0_wp)
  call verificar('WK82: p a 12 km (Pa)', abs(wk%p(49) - 20211.6151230130_wp), 1.0e-6_wp)
  call verificar('WK82: p a 16 km (Pa)', abs(wk%p(65) - 10786.9213490039_wp), 1.0e-6_wp)
  call verificar('WK82: T a 6 km (K)', abs(wk%t(25) - 257.8650858912_wp), 1.0e-8_wp)

  if (falhas > 0) error stop 'nivel 3: ha testes falhando'
  print '(a)', 'nivel 3: todos os testes passaram'

contains

  subroutine verificar(nome, erro, tolerancia)
    character(*), intent(in) :: nome
    real(wp), intent(in) :: erro, tolerancia
    if (erro <= tolerancia) then
      print '(a,a,es10.2)', '  ok    ', nome // ' | erro = ', erro
    else
      print '(a,a,es10.2)', '  FALHA ', nome // ' | erro = ', erro
      falhas = falhas + 1
    end if
  end subroutine verificar

end program test_nivel3
