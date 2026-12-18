!> Precisao numerica e constantes fisicas, em unidades do SI.
!> Valores iguais aos do MetPy 1.7 (metpy.constants), para permitir validacao cruzada.
module termo_constantes
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private

  integer, parameter, public :: wp = real64   !! precisao de trabalho (dupla)

  real(wp), parameter, public :: R_UNIV = 8.314462618_wp       !! constante universal dos gases [J mol-1 K-1]
  real(wp), parameter, public :: M_AR   = 28.96546e-3_wp       !! massa molar do ar seco [kg mol-1]
  real(wp), parameter, public :: M_AGUA = 18.015268e-3_wp      !! massa molar da agua [kg mol-1]

  real(wp), parameter, public :: RD  = R_UNIV / M_AR           !! constante do ar seco [J kg-1 K-1]
  real(wp), parameter, public :: RV  = R_UNIV / M_AGUA         !! constante do vapor [J kg-1 K-1]
  real(wp), parameter, public :: EPS = M_AGUA / M_AR           !! razao entre massas molares [-]
  real(wp), parameter, public :: CPD = 3.5_wp * RD             !! calor especifico do ar seco a p constante [J kg-1 K-1]
  real(wp), parameter, public :: KAPPA = RD / CPD              !! Rd/cp [-]
  real(wp), parameter, public :: CPV = RV * 1.33_wp / 0.33_wp  !! cp do vapor, razao cp/cv = 1,33 [J kg-1 K-1]
  real(wp), parameter, public :: CPL = 4219.4_wp               !! calor especifico da agua liquida [J kg-1 K-1]
  real(wp), parameter, public :: LV0 = 2.50084e6_wp            !! calor latente de vaporizacao em T0 [J kg-1]
  real(wp), parameter, public :: T0  = 273.16_wp               !! ponto triplo da agua [K]
  real(wp), parameter, public :: ES0 = 611.2_wp                !! pressao de vapor de saturacao em T0 [Pa]
  real(wp), parameter, public :: G   = 9.80665_wp              !! gravidade padrao [m s-2]
  real(wp), parameter, public :: P0  = 1.0e5_wp                !! pressao de referencia [Pa]
  real(wp), parameter, public :: RHO_AGUA = 999.97495_wp       !! densidade da agua liquida [kg m-3]
end module termo_constantes
