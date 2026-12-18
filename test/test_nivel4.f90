!> Testes do nivel 4: leitura de um wrfout sintetico (dados/wrfout_sintetico.nc, 3 x 2
!> colunas de Weisman e Klemp, 1982) e CAPE, CIN e agua precipitavel por coluna contra o
!> MetPy 1.7.1 (validacao/gerar_wrfout_sintetico.py).
program test_nivel4
  use termo_constantes, only: wp
  use termo_wrf, only: dados_wrf, ler_wrfout, calcular_indices
  implicit none
  integer :: falhas = 0
  type(dados_wrf) :: w
  real(wp), allocatable :: cape(:,:), cin(:,:), pw(:,:)
  ! ordem: i varia primeiro (west_east), depois j (south_north)
  real(wp), parameter :: CAPE_REF(6) = [215.996884093835_wp, 907.6543868725208_wp, &
    1878.0496184390147_wp, 521.5127057256742_wp, 1362.1860581932067_wp, 2450.42390778318_wp]
  real(wp), parameter :: CIN_REF(6) = [-180.27356081738714_wp, -93.0328637239943_wp, &
    -47.76927567485991_wp, -129.65987838425986_wp, -66.15256980996594_wp, -31.823027684015372_wp]
  real(wp), parameter :: PW_REF(6) = [39.125983185767225_wp, 42.985437366512684_wp, &
    46.036279566749606_wp, 41.168265806416656_wp, 44.5993109458567_wp, 47.26896721493942_wp]

  call ler_wrfout('dados/wrfout_sintetico.nc', w)
  call verificar('dimensoes 3 x 2 x 64', real(abs(w%nx - 3) + abs(w%ny - 2) + abs(w%nz - 64), wp), 0.0_wp)
  call verificar('tempo', merge(0.0_wp, 1.0_wp, w%tempo == '2022-11-30_12:00:00'), 0.0_wp)

  call calcular_indices(w, cape, cin, pw, modo_metpy=.true.)
  call verificar('CAPE nas 6 colunas (J/kg)', maxval(abs(reshape(cape, [6]) - CAPE_REF)), 0.05_wp)
  call verificar('CIN nas 6 colunas (J/kg)', maxval(abs(reshape(cin, [6]) - CIN_REF)), 0.05_wp)
  call verificar('agua precipitavel nas 6 colunas (mm)', maxval(abs(reshape(pw, [6]) - PW_REF)), 1.0e-6_wp)

  if (falhas > 0) error stop 'nivel 4: ha testes falhando'
  print '(a)', 'nivel 4: todos os testes passaram'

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

end program test_nivel4
