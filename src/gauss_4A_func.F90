module gauss_casim_micro

  !< Calculate the integral needed in the aggregation calculations
  !<
  !< OPTIMISATION POTENTIAL - LOOKUP

  use variable_precision, only: wp
  use mphys_switches, only: max_mu
  implicit none
  private

  integer, parameter :: maxq = 5
  real(wp) :: gaussfunc_save(maxq) ! max 5 values - I.e. this is only used with 2m schemes
  ! should be extended
  integer, parameter, private :: nbins_a = 50
  real(wp) :: gaussfunc_save_2D(nbins_a,maxq)
  logical :: l_save_2D(nbins_a,maxq) = .false.

!$OMP THREADPRIVATE(gaussfunc_save, gaussfunc_save_2D, l_save_2D)

  character(len=*), parameter, private :: ModuleName='GAUSS_CASIM_MICRO'

  public gauss_casim_func, gaussfunclookup, gaussfunclookup_2d
contains

  subroutine gaussfunclookup(iq, gauss_value, a, b)

    use vernier_mod, only: vernier_start, vernier_stop, vik
    use vernier_timing_mod, only: lprof_casim
    implicit none

    ! Subroutine arguments
    integer, intent(in) :: iq !< parameter index relating to variable we're considering
    real(wp), intent(out) :: gauss_value !< returned value
    real(wp), intent(in), optional :: a, b  !< Value of a and b to use. Only required if initializing

    ! Local variables
    character(len=*), parameter :: RoutineName='GAUSSFUNCLOOKUP'

    integer(kind=vik) :: vnr_handle_1
    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lprof_casim) CALL vernier_start(vnr_handle_1, ModuleName//':'//RoutineName)

    if ( present(a) .and. present(b)) then
      gauss_value=gauss_casim_func(a,b)
      gaussfunc_save(iq)=gauss_casim_func(a,b)
    else
      gauss_value=gaussfunc_save(iq)
    end if

    IF (lprof_casim) CALL vernier_stop(vnr_handle_1)

  end subroutine gaussfunclookup

  subroutine gaussfunclookup_2d(iq, gauss_value, a, b)

    use vernier_mod, only: vernier_start, vernier_stop, vik
    use vernier_timing_mod, only: lprof_casim
    implicit none

    ! Subroutine arguments
    integer, intent(in) :: iq !< parameter index relating to variable we're considering
    real(wp), intent(out) :: gauss_value !< returned value
    real(wp), intent(in) :: a, b  !< Value of a and b to use.  (a is mu, b is b_x)

    ! Local variables
    integer :: ibin ! mu(a) bin in which we sit

    character(len=*), parameter :: RoutineName='GAUSSFUNCLOOKUP_2D'

    integer(kind=vik) :: vnr_handle_2
    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lprof_casim) CALL vernier_start(vnr_handle_2, ModuleName//':'//RoutineName)

    ibin=int((a/max_mu)*(nbins_a-1))+1
    if (.not. l_save_2D(ibin,iq)) then
      gauss_value=gauss_casim_func(a,b)
      gaussfunc_save_2d(ibin,iq)=gauss_casim_func(a,b)
      l_save_2D(ibin,iq)=.true.
    else
      gauss_value=gaussfunc_save_2d(ibin,iq)
    end if

    IF (lprof_casim) CALL vernier_stop(vnr_handle_2)

  end subroutine gaussfunclookup_2d

  function gauss_casim_func(a, b)

    use vernier_mod, only: vernier_start, vernier_stop, vik
    use vernier_timing_mod, only: lprof_casim
    implicit none

    ! Subroutine arguments
    real(wp), intent(in) :: a, b !< function arguments

    ! Local variables
    real(wp), parameter ::   tmax = 18.0    !< Limit of integration
    real(wp), parameter ::   dt   = 0.08   !< step size
    real(wp) :: gauss_sum, t1, t2
    real(wp) :: Gauss_casim_Func

    character(len=*), parameter :: RoutineName='GAUSS_CASIM_FUNC'

    integer(kind=vik) :: vnr_handle_3
    !--------------------------------------------------------------------------
    ! End of header, no more declarations beyond here
    !--------------------------------------------------------------------------
    IF (lprof_casim) CALL vernier_start(vnr_handle_3, ModuleName//':'//RoutineName)

    gauss_sum=0.0
    t1=0.5*dt
    Gaus_t1: do while (t1 <= tmax)
      t2=0.5*dt
      Gaus_t2: do while (t2 <= tmax)
        gauss_sum=gauss_sum+(t1+t2)**2*abs((t1**b)-(t2**b))*(t1**a)*(t2**a)*exp(-(t1+t2))
        t2=t2+dt
      end do Gaus_t2
      t1=t1+dt
    end do Gaus_t1
    Gauss_casim_Func=gauss_sum*dt*dt

    IF (lprof_casim) CALL vernier_stop(vnr_handle_3)

  end function Gauss_casim_Func
end module gauss_casim_micro
