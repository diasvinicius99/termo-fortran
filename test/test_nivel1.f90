!> Testes do nivel 1 contra valores de referencia do MetPy 1.7.1 (calculados em dez/2026).
program test_nivel1
  use termo_constantes, only: wp
  use termo_umidade
  implicit none
  integer :: falhas = 0
  real(wp), parameter :: t_ref(5)  = [253.15_wp, 273.15_wp, 288.15_wp, 298.15_wp, 308.15_wp]
  real(wp), parameter :: es_ref(5) = [125.493577457922_wp, 610.7562873151444_wp, &
                                      1703.1021626305517_wp, 3162.345599110219_wp, 5609.40795244243_wp]
  real(wp) :: es(5)

  es = pressao_vapor_saturacao(t_ref)          ! chamada elemental sobre o array inteiro
  call verificar('es (Ambaum, 2020)', maxval(abs(es - es_ref) / es_ref), 1.0e-12_wp)
  call verificar('rs a 850 hPa e 20 C', abs(razao_mistura_saturacao(293.15_wp, 85000.0_wp) &
                 - 0.017566180426192395_wp), 1.0e-14_wp)
  call verificar('Tv', abs(temperatura_virtual(283.0_wp, 0.012_wp) - 285.0397088301652_wp), 1.0e-10_wp)
  call verificar('theta', abs(temperatura_potencial(293.15_wp, 85000.0_wp) - 307.0831025391967_wp), 1.0e-10_wp)
  ! Consistencia interna: es(Td(e)) deve devolver e
  call verificar('es(Td(e)) = e', abs(pressao_vapor_saturacao(ponto_orvalho(2200.0_wp)) - 2200.0_wp), 1.0e-6_wp)

  if (falhas > 0) error stop 'nivel 1: ha testes falhando'
  print '(a)', 'nivel 1: todos os testes passaram'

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

end program test_nivel1
