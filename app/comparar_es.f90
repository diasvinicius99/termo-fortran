!> Demonstracao do nivel 1: compara Ambaum (2020) e Bolton (1980) de -40 a 40 C.
program comparar_es
  use termo_constantes, only: wp
  use termo_umidade, only: pressao_vapor_saturacao, pressao_vapor_saturacao_bolton
  implicit none
  integer :: i
  real(wp) :: t, a, b
  print '(a)', '   T (C)   es Ambaum (Pa)   es Bolton (Pa)   diferenca (%)'
  do i = -40, 40, 10
    t = 273.15_wp + real(i, wp)
    a = pressao_vapor_saturacao(t)
    b = pressao_vapor_saturacao_bolton(t)
    print '(i8, 2f17.3, f16.4)', i, a, b, 100.0_wp * (b - a) / a
  end do
end program comparar_es
