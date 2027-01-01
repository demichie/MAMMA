!*********************************************************************
!> \brief Steady state equations integration
!
!> This module contains the subroutine for the integration of the 
!> model equations with the shooting technique.
!> \date 07/09/2012
!> @author 
!> Mattia de' Michieli Vitturi
!*********************************************************************

MODULE steady_solver
  ! external variables
  USE geometry, ONLY : z0 , zN, zeta_exit , radius, pi

  USE parameters, ONLY : n_eqns , n_vars
  USE parameters, ONLY : max_nl_iter
  USE parameters, ONLY : verbose_level
  USE parameters, ONLY : method_of_moments_flag

  USE parameters, ONLY : idx_p1 , idx_p2 , idx_u1 , idx_u2 , idx_T ,		&
       idx_xd_first , idx_xd_last , idx_alfa_first , idx_alfa_last ,		&
       idx_cry_eqn_first , idx_cry_eqn_last , idx_lithics_eqn ,			&
       idx_components_first , idx_components_last
  
  USE parameters, ONLY : idx_mix_mass_eqn , idx_vol1_eqn , idx_mix_mom_eqn ,		&
       idx_rel_vel_eqn , idx_mix_engy_eqn , idx_dis_gas_eqn_first ,		&
       idx_dis_gas_eqn_last , idx_ex_gas_eqn_first , idx_ex_gas_eqn_last ,		&
       idx_cry_eqn_first , idx_cry_eqn_last,  idx_lithics ,			&
       idx_components_eqn_first , idx_components_eqn_last
  
  USE equations, ONLY : lateral_degassing_flag
  USE equations, ONLY : lateral_degassing
  USE equations, ONLY : alfa2_lat_thr

  USE constitutive, ONLY : explosive_flag

  USE init, ONLY : p_out

  USE equations, ONLY : isothermal

  IMPLICIT NONE

  REAL*8 :: zeta
  REAL*8, ALLOCATABLE :: fluxes_old(:)
  REAL*8, ALLOCATABLE :: nh_terms_old(:)
  REAL*8 :: zeta_old , dz_max
  LOGICAL :: increase_flow_rate
  INTEGER :: nl_iter
  ! Reference mesh for the final shooting iterations.
  REAL*8, ALLOCATABLE, PRIVATE :: nodes(:)
  INTEGER, PRIVATE :: node_count, event_node
  REAL*8, PRIVATE :: event_step
  LOGICAL, PRIVATE :: reuse_mesh = .FALSE.

CONTAINS

  !******************************************************************************
  !> \brief Shooting Method
  !
  !> This subroutine search for the steady solution using a Shooting Method for 
  !> Two-Point Boundary Value Problems. A bisection method is used to find the
  !> value of inlet velocity, in order to reach the desired prescribed boundary
  !> condition at the exit.
  !> \date 13/03/2013
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE steady_shooting

    ! external procedures
    USE constitutive, ONLY : eos
    USE constitutive, ONLY : eval_densities
    USE equations, ONLY : phys_var_qp
    USE init, ONLY : init_steady

    ! external variables
    USE constitutive, ONLY : rho_m, rho_c, rho_mix, u_mix, u_1, u_2
    USE constitutive, ONLY : p_1 , p_2 , T , s_1, s_2, e_1, e_2
    USE constitutive, ONLY : rho_2 , rho_g, rho_1, rho_l
    USE constitutive, ONLY : mu_1, mu_2, s_c, mu_c, s_g, mu_g, e_l
    USE constitutive, ONLY : e_c, e_g, e_m, mu_m, s_m, s_l, mu_l
    USE init, ONLY : u1_in
    USE parameters, ONLY : shooting
    USE parameters, ONLY : eps_conv, mach_tol
    USE geometry, ONLY : update_radius

    IMPLICIT NONE

    REAL*8, ALLOCATABLE :: qp(:)
    REAL*8 :: V_0 , V_1, V_2
    REAL*8 :: u_inlet
    LOGICAL :: check_flow_rate
    INTEGER :: iter
    REAL*8 :: extrap_z , extrap_z_p , extrap_z_mach
    INTEGER :: extrap_flag
    REAL*8 :: r_p_1 , r_p_2 , r_p
    REAL*8 :: mach
    REAL*8 :: V_temp, failed_upper, accepted_p, accepted_mach
    LOGICAL :: have_low, have_high, flag_output
    LOGICAL :: verify_low, verify_high, accepted_mesh
    REAL*8 :: expansion, retry_velocity
    INTEGER :: rebuilds
    LOGICAL :: rebuilding
    INTEGER :: attempt
    REAL*8 :: initial_mass_flow_rate, final_mass_flow_rate

    IF (shooting) THEN
       IF (.NOT.(p_out>0.D0)) ERROR STOP 'Shooting requires positive outlet pressure'
       IF (mach_tol<=0.D0.OR.mach_tol>=1.D0.OR.eps_conv<=0.D0.OR.eps_conv>=1.D0) &
            ERROR STOP 'Invalid shooting tolerance'
    END IF

    ALLOCATE( qp( n_vars ) )
    ALLOCATE( fluxes_old( n_eqns ) )
    ALLOCATE( nh_terms_old( n_eqns ) )

    V_temp = u1_in
    IF (shooting.AND.V_temp<=0.D0) V_temp=1.D0
    flag_output = .FALSE.

    u_inlet = V_temp

    CALL init_steady( u_inlet , qp )
    CALL phys_var_qp(qp)
    CALL eos
    CALL eval_densities

    IF ( verbose_level .GE. 1 ) THEN
       p_1 = DCMPLX( qp(idx_p1) , 0.D0 ) 
       p_2 = DCMPLX( qp(idx_p2) , 0.D0 )
       u_1 = DCMPLX( qp(idx_u1) , 0.D0 ) 
       u_2 = DCMPLX( qp(idx_u2) , 0.D0 ) 
       T = DCMPLX( qp(idx_T) , 0.D0 )

       WRITE(*,*) ''
       WRITE(*,*) '<<<<<<<<<<<< ThermoPhysical quantities >>>>>>>>>>>'
       WRITE(*,*) 'P_1 =', REAL(p_1)
       WRITE(*,*) 'P_2 =', REAL(p_2)
       WRITE(*,*) 'T =', REAL(T)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_c =', REAL(rho_c)
       WRITE(*,*) 's_c =', REAL(s_c)
       WRITE(*,*) 'e_c =', REAL(e_c)
       WRITE(*,*) 'enth_c =', REAL(e_c + p_1 / rho_c)
       WRITE(*,*) 'gibbs_c =', REAL(mu_c)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_g =', REAL(rho_g)
       WRITE(*,*) 's_g =', REAL(s_g)
       WRITE(*,*) 'e_g =', REAL(e_g)
       WRITE(*,*) 'enth_g =', REAL(e_g + p_2 / rho_g)
       WRITE(*,*) 'gibbs_g =', REAL(mu_g)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_m =', REAL(rho_m)
       WRITE(*,*) 's_m =', REAL(s_m)
       WRITE(*,*) 'e_m =', REAL(e_m)
       WRITE(*,*) 'enth_m =', REAL(e_m + p_1 / rho_m)
       WRITE(*,*) 'gibbs_m =', REAL(mu_m)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_l =', REAL(rho_l)
       WRITE(*,*) 's_l =', REAL(s_l)
       WRITE(*,*) 'e_l =', REAL(e_l)
       WRITE(*,*) 'enth_l =', REAL(e_l + p_1 / rho_l)
       WRITE(*,*) 'gibbs_l =', REAL(mu_l)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_1 =', REAL(rho_1)
       WRITE(*,*) 's_1 =', REAL(s_1)
       WRITE(*,*) 'e_1 =', REAL(e_1)
       WRITE(*,*) 'enth_1 =', REAL(e_1 + p_1 / rho_1)
       WRITE(*,*) 'gibbs_1 =', REAL(mu_1)
       WRITE(*,*) ''

       WRITE(*,*) 'rho_2 =', REAL(rho_2)
       WRITE(*,*) 's_2 =', REAL(s_2)
       WRITE(*,*) 'e_2 =', REAL(e_2)
       WRITE(*,*) 'enth_2 =', REAL(e_2 + p_2 / rho_2)
       WRITE(*,*) 'gibbs_2 =', REAL(mu_2)
       WRITE(*,*) ''
       WRITE(*,*) '<<<<<<<<<<<<<<<<<<<<<<<<<>>>>>>>>>>>>>>>>>>>>>>>>>'

    END IF

    ! Only a completed integration or a physical boundary may define a
    ! bracket endpoint. A stalled trial merely limits the next search step.
    have_low = .FALSE.
    have_high = .FALSE.
    failed_upper = HUGE(1.D0)
    DO attempt=1,64
       IF (attempt>1) THEN
          u_inlet=V_temp
          CALL init_steady(u_inlet,qp)
          CALL phys_var_qp(qp)
       END IF
       zeta=z0
       CALL update_radius(zeta)
       initial_mass_flow_rate=REAL(rho_mix*u_mix)*pi*radius*radius
       WRITE(*,*) '********* V_inlet = ',V_temp,'**********'
       WRITE(*,*) 'Initial mass flow rate = ',initial_mass_flow_rate,' kg/s'
       CALL integrate_equations(qp,flag_output,extrap_z,extrap_z_p, &
            extrap_z_mach,extrap_flag,r_p_1,r_p_2,mach)

       IF (.NOT.shooting) THEN
          zeta_exit=zeta
          CALL init_steady(u_inlet,qp)
          CALL phys_var_qp(qp)
          WRITE(*,*) 'Saving solution for V at the inlet',V_temp
          CALL integrate_equations(qp,.TRUE.,extrap_z,extrap_z_p, &
               extrap_z_mach,extrap_flag,r_p_1,r_p_2,mach)
          CALL update_radius(zeta)
          WRITE(*,*) 'Final mass flow rate   = ',REAL(rho_mix*u_mix)*pi*radius*radius,' kg/s'
          RETURN
       END IF

       IF (extrap_flag>=5) THEN
          WRITE(*,*) 'Discarding stalled trial (V, z, flag)',V_temp,zeta,extrap_flag
          IF (.NOT.have_high) failed_upper=V_temp
       ELSE IF (increase_flow_rate) THEN
          V_0=V_temp
          accepted_p=MIN(r_p_1,r_p_2)
          accepted_mach=mach
          have_low=.TRUE.
       ELSE
          V_2=V_temp
          have_high=.TRUE.
       END IF
       IF (have_low.AND.have_high) EXIT

       IF (.NOT.have_low) THEN
          V_temp=0.5D0*V_temp
       ELSE IF (failed_upper<HUGE(1.D0)) THEN
          V_temp=V_0+0.5D0*(failed_upper-V_0)
          IF (V_temp<=V_0.OR.V_temp>=failed_upper) EXIT
       ELSE
          V_temp=2.D0*V_0
       END IF
       IF (V_temp<=0.D0.OR.V_temp>=HUGE(1.D0)) EXIT
    END DO
    IF (.NOT.(have_low.AND.have_high)) ERROR STOP 'Cannot bracket the inlet velocity'
    WRITE(*,*) 'Initial shooting bracket',V_0,V_2

    check_flow_rate = .FALSE.
    verify_low=.FALSE.
    verify_high=.FALSE.
    accepted_mesh=.FALSE.
    rebuilding=.FALSE.
    rebuilds=0

    iter = 0

    DO WHILE ( .NOT. check_flow_rate )

       iter = iter + 1

       IF (iter>120) ERROR STOP 'Shooting iteration limit reached'
       ! Once the bracket is at roundoff, more bisections cannot resolve
       ! a jump in the discrete outlet residual. Rebuild both endpoints.
       IF (.NOT.rebuilding.AND..NOT.verify_low.AND..NOT.verify_high.AND. &
            V_2-V_0<=64.D0*SPACING(V_0)) THEN
          WRITE(*,*) 'Unresolved outlet on reference mesh',V_0,V_2,accepted_p,accepted_mach
          CALL restart_mesh(V_0)
       END IF
       IF (rebuilding.OR.verify_low) THEN
          V_1=retry_velocity
       ELSE IF (verify_high) THEN
          V_1=V_2
       ELSE
          V_1=0.5D0*(V_0+V_2)
       END IF

       WRITE(*,*) '********* V_inlet = ',V_1,'********** iter = ', iter
       WRITE(*,*) 'V_0 = ',V_0,' V_1 = ',V_1,' V_2 = ',V_2
       WRITE(*,*) 'Delta V = ', 0.5D0 * ( V_2 - V_0 )

       u_inlet = V_1

       CALL init_steady( u_inlet , qp )

       CALL phys_var_qp(qp)

       flag_output = .FALSE.

       zeta = z0
       CALL update_radius(zeta)
       initial_mass_flow_rate = REAL(rho_mix * u_mix)*pi*radius*radius
       
       CALL integrate_equations( qp , flag_output , extrap_z , extrap_z_p ,     &
            extrap_z_mach , extrap_flag , r_p_1 , r_p_2 , mach )

       IF (extrap_flag>=5) THEN
          WRITE(*,*) 'Stalled integration (V, z, p1, Mach, flag)',V_1,zeta,r_p_1,mach,extrap_flag
          IF (rebuilding) ERROR STOP 'Integration stalled on a fresh adaptive mesh'
          CALL restart_mesh(V_1)
          CYCLE
       END IF
       CALL update_radius(zeta)
       final_mass_flow_rate = REAL(rho_mix * u_mix)*pi*radius*radius
       WRITE(*,*) 'Initial mass flow rate = ',initial_mass_flow_rate,' kg/s'
       WRITE(*,*) 'Final mass flow rate   = ',final_mass_flow_rate,' kg/s'
       WRITE(*,*) 'Trial (z, p1, p2, Mach)',zeta,r_p_1,r_p_2,mach
       IF (rebuilding) THEN
          ! The old sign information belonged to a different grid. Find
          ! a fresh subcritical trajectory and recheck the upper bound.
          IF (.NOT.increase_flow_rate) THEN
             retry_velocity=MAX(0.5D0*V_1,V_1-expansion)
             expansion=2.D0*expansion
             CYCLE
          END IF
          V_2=V_1+expansion
          rebuilding=.FALSE.
       END IF
       ! The lower bound came from a freely adapted integration. Replaying
       ! that trajectory can change its sign, e.g. near fragmentation.
       ! Never bisect or accept until both signs refer to the current mesh.
       IF (verify_low) THEN
          IF (.NOT.increase_flow_rate) THEN
             V_2=V_1
             retry_velocity=MAX(0.5D0*V_1,V_1-expansion)
             expansion=2.D0*expansion
             CYCLE
          END IF
          V_0=V_1
          accepted_p=MIN(r_p_1,r_p_2)
          accepted_mach=mach
          accepted_mesh=.TRUE.
          expansion=V_2-V_0
          verify_low=.FALSE.
          verify_high=.TRUE.
          CYCLE
       END IF
       ! Keep the admissible endpoint even when the last trial stopped
       ! below the vent. Never save a supercritical or underpressure trial.
       IF (increase_flow_rate) THEN
          V_0=V_1
          accepted_p=MIN(r_p_1,r_p_2)
          accepted_mach=mach
          accepted_mesh=reuse_mesh
          IF (verify_high) THEN
             expansion=2.D0*expansion
             V_2=V_0+expansion
             CYCLE
          END IF
          ! Prevent discontinuous changes of the adaptive mesh from
          ! dominating small outlet residuals. Recheck both bounds.
          IF (.NOT.reuse_mesh.AND.(V_2-V_0<1.D-3*V_0.OR.rebuilds>0)) THEN
             reuse_mesh=.TRUE.
             verify_low=.TRUE.
             retry_velocity=V_0
             expansion=V_2-V_0
             WRITE(*,*) 'Reference grid for shooting',node_count
             CYCLE
          END IF
       ELSE
          verify_high=.FALSE.
          V_2=V_1
       END IF

       check_flow_rate = (V_2-V_0)<=eps_conv*V_0 .AND. &
            accepted_p>=p_out .AND. accepted_mach<=1.D0 .AND. &
            (accepted_p-p_out<=eps_conv*p_out .OR. 1.D0-accepted_mach<=mach_tol)
       IF (check_flow_rate) WRITE(*,*) 'Outlet residuals (dV/V, dP/P, Mach-1)', &
            (V_2-V_0)/V_0, (accepted_p-p_out)/p_out, accepted_mach-1.D0
       IF ( verbose_level .GE. 1 ) READ(*,*)

    END DO

    ! --- Integrate again with the found value of u_inlet saving the output -----

    flag_output = .TRUE.
    reuse_mesh=accepted_mesh
    zeta_exit = zN
    V_1 = V_0
    u_inlet = V_1

    CALL init_steady( u_inlet , qp )

    CALL phys_var_qp( qp )

    WRITE(*,*) 'Number of iterations',iter
    WRITE(*,*) 'Saving solution for V at the inlet',V_1

    CALL integrate_equations( qp , flag_output , extrap_z , extrap_z_p ,         &
         extrap_z_mach , extrap_flag , r_p_1 , r_p_2 , mach )

    r_p=MIN(r_p_1,r_p_2)
    IF (zeta/=zN.OR..NOT.increase_flow_rate.OR. &
         .NOT.(ABS(r_p-accepted_p)<=1.D-9*accepted_p.AND.ABS(mach-accepted_mach)<=1.D-9)) &
         ERROR STOP 'Saved profile differs from accepted shooting trial'
    WRITE(*,*) 'Saved outlet (pressure, Mach)',r_p,mach

    reuse_mesh=.FALSE.
    IF (ALLOCATED(nodes)) DEALLOCATE(nodes)
  CONTAINS

    SUBROUTINE restart_mesh(velocity)
      REAL*8, INTENT(IN) :: velocity

      rebuilds=rebuilds+1
      IF (rebuilds>2) ERROR STOP 'Cannot resolve outlet after rebuilding the shooting mesh'
      retry_velocity=velocity
      expansion=MAX(V_2-V_0,eps_conv*velocity,128.D0*SPACING(velocity))
      reuse_mesh=.FALSE.
      verify_low=.FALSE.
      verify_high=.FALSE.
      rebuilding=.TRUE.
      WRITE(*,*) 'Rebuilding shooting mesh at inlet velocity',velocity
    END SUBROUTINE restart_mesh

  END SUBROUTINE steady_shooting

  !******************************************************************************
  !> \brief Steady state integration
  !
  !> This subroutine integrate the steady equations for magma ascent along the 
  !> conduit, givent the state qp at the base of the conduit. The integration
  !> ends if one of the top boundary condition is reached befor the top or if the
  !> top of the conduit is reached.
  !> \param[in,out] qp           physical variables at the inlet
  !> \param[in]     flag_output  flag to determine if the output has to be saved
  !> \param[out]    extrap_z     depht at which the bdry condition is reached
  !> \param[out]    extrap_z_p   depht at which the bdry condition is reached
  !> \param[out]    extrap_z_mach depht at which the bdry condition is reached
  !> \param[out]    extrap_flag  flag for the bdry condition reached
  !> \param[out]    r_p_1        exit phase 1 pressure
  !> \param[out]    r_p_2        exit phase 2 (exsolved gas) pressure
  !> \param[out]    mach         Mach at the exit 
  !> \date 15/08/2011
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE integrate_equations( qp , flag_output , extrap_z , extrap_z_p ,    &
       extrap_z_mach , extrap_flag , r_p_1 , r_p_2 , mach , sample )

    ! external procedures

    USE parameters, ONLY : idx_cry_first , idx_cry_last, idx_u1

    USE constitutive, ONLY : eos
    USE constitutive, ONLY : sound_speeds

    USE constitutive, ONLY : eval_densities
    USE constitutive, ONLY : f_alfa3, f_alfa
    USE constitutive, ONLY : mixture_viscosity

    USE equations, ONLY : eval_nonhyperbolic_terms_qp
    USE equations, ONLY : eval_fluxes_qp
    USE equations, ONLY : phys_var_qp

    USE geometry, ONLY : update_radius

    ! external variables
    USE constitutive, ONLY : fragmentation_model , frag_thr , frag_eff ,     &
       g_inf , frag_sr_thr
    USE constitutive, ONLY : rho_mix, u_mix
    USE constitutive, ONLY : visc_mix, visc_melt

    USE inpout, ONLY : output_steady

    ! external variables
    USE constitutive, ONLY : zeta_lith

    USE geometry, ONLY : comp_cells, radius

    USE parameters, ONLY : shooting

    USE parameters, ONLY : step_tol, n_gas, dz_limit

    IMPLICIT NONE

    interface
       subroutine sample(x,v,fragmented)
         real*8,intent(in)::x,v(:)
         logical,intent(in)::fragmented
       end subroutine
    end interface
    optional :: sample
    REAL*8, INTENT(INOUT) :: qp(n_eqns)
    LOGICAL, INTENT(IN) :: flag_output
    REAL*8,INTENT(OUT) :: extrap_z , extrap_z_p , extrap_z_mach
    INTEGER,INTENT(OUT) :: extrap_flag
    REAL*8, INTENT(OUT) :: r_p_1 , r_p_2
    REAL*8, INTENT(OUT) :: mach

    !> Integration step
    REAL*8 :: dz

    !> Sound speed of the mixture
    REAL*8 :: C_mix

    !> Variables used to define the new value of the integration step
    REAL*8 :: check_error, coeff_z

    REAL*8 :: r_alfa_2

    LOGICAL :: fragmentation

    !> Solution at the previous integration step
    REAL*8 :: qp_old(n_eqns)

    !> Solution obtained integrating with full step 
    REAL*8 :: qp_full(n_eqns)

    !> Solution obtained integrating with one half step
    REAL*8 :: qp_half(n_eqns)

    !> Solution obtained integrating with two half steps
    REAL*8 :: qp_half2(n_eqns)

    REAL*8 :: fluxes_temp(n_vars) , nh_terms_temp(n_vars)

    REAL*8 :: dqp_dz(n_vars)

    LOGICAL :: check_convergence



    REAL*8 :: alfa_2_half2, alfa_2_qp

    REAL*8 :: strain_rate_qp

    REAL*8 ::  beta_c_tot_half2, beta_c_tot_full, beta_c_tot_qp

    REAL*8 ::  mixture_viscosity_half2, mixture_viscosity_full, mixture_viscosity_qp

    REAL*8 ::  melt_viscosity_half2, melt_viscosity_full, melt_viscosity_qp

    REAL*8 :: remaining, hleft, hright, gleft, gright, frac, gnow
    INTEGER :: event_iter, step_budget, target
    REAL*8 :: proposed, local_tol
    REAL*8 :: u_1_old

    INTEGER :: counter


    zeta = z0

    CALL update_radius(zeta)

    IF ( ( .NOT. shooting ) .OR. ( flag_output ) ) CALL output_steady( zeta , qp , radius )

    dz_max = ( zN - z0 ) / comp_cells

    IF (dz_limit>0.D0) dz_max=MIN(dz_max,dz_limit)
    IF (.NOT.(step_tol>0.D0.AND.step_tol<1.D0)) ERROR STOP 'Invalid STEP_TOL'
    step_budget=10*comp_cells
    step_budget=MAX(step_budget,10*CEILING((zN-z0)/dz_max))
    dz = dz_max
    IF (shooting.AND..NOT.reuse_mesh.AND..NOT.present(sample)) THEN
       IF (.NOT.ALLOCATED(nodes)) ALLOCATE(nodes(step_budget))
       event_node=0
       node_count=0
    END IF
    ! Leave headroom for nearby inlet velocities when building the grid.
    local_tol=step_tol
    IF (shooting.AND..NOT.reuse_mesh) local_tol=0.75D0*step_tol
    target=1

    IF ( verbose_level .GE. 1 ) THEN

       WRITE(*,*) 'qp = '
       WRITE(*,*) qp

       READ(*,*)

    ENDIF

    lateral_degassing = .FALSE.
    fragmentation = .FALSE.

    check_error = 1.D0

    dqp_dz(1:n_vars) = 0.D0 

    counter = 1

    frag_eff = 0.D0

    u_1_old = qp( idx_u1 )
    strain_rate_qp = 0.0

    zeta_integration:DO

       counter = counter + 1

       IF ( counter .GT. step_budget ) THEN

          WRITE(*,*)'Convergence error: Too many iterations'
          WRITE(*,*)'counter = ', counter
          if (present(sample)) then
             extrap_flag=6
             return
          end if
          ERROR STOP 'Spatial integration failed'

       END IF

       zeta_old = zeta

       qp_old = qp

       u_1_old = qp_old( idx_u1 )

       zeta_lith = zeta

       CALL update_radius(zeta)
       
       IF ( verbose_level .GE. 1 ) THEN 
       
          WRITE(*,*) 'zeta, radius, counter',zeta, radius, counter

       END IF

       CALL eval_fluxes_qp( r_qp = qp_old , r_flux = fluxes_old )

       CALL eval_nonhyperbolic_terms_qp( r_qp = qp_old , r_nh_term_impl =       &
            nh_terms_old )

       IF ( verbose_level .GE. 3 ) THEN

          WRITE(*,*) 'Non hyperbolic term = '
          WRITE(*,*) nh_terms_old/(radius**2)
          READ(*,*)

       END IF

       IF ( isothermal ) THEN

          fluxes_old(idx_mix_engy_eqn) = qp_old(idx_T)
          nh_terms_old(idx_mix_engy_eqn) = 0.D0

       END IF

       ! Bound the step near the vent and land exactly on the outlet.
       remaining=zN-zeta_old
       dz=MIN(dz,MAX(dz_max/32.D0,0.05D0*remaining))
       IF (reuse_mesh) THEN
          ! A rejected step can add nodes. Relocate fragmentation from
          ! scratch, then resume at the next downstream mesh point.
          DO WHILE (target<=node_count)
             ! A shifted fragmentation point can leave a tiny remainder
             ! after a full step. Skip only redundant interior targets,
             ! never the event or the vent. Adaptive error control stays on.
             IF (nodes(target)-zeta_old>16*SPACING(zeta_old)) THEN
                IF (target==event_node.OR.target==node_count) EXIT
                IF (nodes(target)-zeta_old>=1.D-6) EXIT
             END IF
             target=target+1
          END DO
          IF (target<=node_count) THEN
             dz=MIN(dz_max,nodes(target)-zeta_old)
             IF (target==event_node) dz=MIN(remaining,event_step)
          END IF
       END IF
       IF (remaining-dz<=16*SPACING(zN)) dz=remaining
       proposed=dz
       hleft=0.D0
       hright=0.D0
       event_iter=0

       IF ( verbose_level .GE. 1 ) WRITE(*,*) 'z = ',zeta,'dz = ',dz

       find_step_loop:DO 

          zeta = zeta_old + dz
          IF (zeta<=zeta_old) THEN
             IF (present(sample)) THEN
                extrap_flag=6
                RETURN
             END IF
             ERROR STOP 'Spatial step below machine resolution'
          END IF

          zeta_lith = zeta 

          CALL update_radius(zeta)

          ! ------------integrate the whole step --------------------------------

          IF ( verbose_level .GE. 1 ) THEN

             WRITE(*,*)''

             WRITE(*,*) '/--------full step---------/'

          END IF

          qp_full = qp_old


          CALL perturbe_qp(qp_full)

          CALL advance_dz( qp_full , dz , check_convergence )

          IF ( .NOT. check_convergence ) THEN

             qp_full = qp_old + dqp_dz * dz

             CALL perturbe_qp(qp_full)

             CALL advance_dz( qp_full , dz , check_convergence )

          END IF

          fluxes_temp = fluxes_old

          nh_terms_temp = nh_terms_old

          IF ( check_convergence ) THEN

             ! ------------integrate the first half step ------------------------

             zeta = zeta_old + 0.5D0 * dz

             zeta_lith = zeta 

             CALL update_radius(zeta)

             IF ( verbose_level .GE. 1 ) THEN

                WRITE(*,*)''

                WRITE(*,*) '/--------fist half step---------/'

             END IF

             qp_half(1:n_vars) = qp_old(1:n_vars)

             CALL perturbe_qp(qp_half)

             CALL advance_dz( qp_half , 0.5 * dz , check_convergence )

             ! if the integration failed try with a different initial guess:
             ! use an average between qp_old and qp_full
             IF ( .NOT. check_convergence ) THEN

                qp_half(1:n_vars) = 0.5D0 * (qp_old(1:n_vars) +                 &
                     qp_full(1:n_vars) )

                CALL perturbe_qp(qp_half)

                CALL advance_dz( qp_half , 0.5 * dz , check_convergence )

             END IF

             ! if the integration failed try with a different initial guess:
             ! use qp_full
             IF ( .NOT. check_convergence ) THEN

                qp_half = qp_full

                CALL perturbe_qp(qp_half)

                CALL advance_dz( qp_half , 0.5 * dz , check_convergence )

             END IF

          END IF

          IF ( check_convergence ) THEN

             ! ------------integrate the second half step -----------------------
             
             zeta = zeta_old + dz

             IF ( verbose_level .GE. 1 ) THEN

                WRITE(*,*)''

                WRITE(*,*) '/--------second half step---------/'

             END IF

             ! use the values from the first step as old values
             CALL update_radius(zeta_old + 0.5D0 * dz)

             CALL eval_fluxes_qp( r_qp = qp_half , r_flux = fluxes_old )

             CALL eval_nonhyperbolic_terms_qp( r_qp = qp_half , r_nh_term_impl =&
                  nh_terms_old )

             IF ( isothermal ) THEN

                fluxes_old(idx_mix_engy_eqn) = qp_old(idx_T)
                nh_terms_old(idx_mix_engy_eqn) = 0.D0

             END IF

             zeta_lith = zeta 

             CALL update_radius(zeta)

             ! use the solution of the whole step as initial guess
             qp_half2 = qp_half

             CALL perturbe_qp(qp_half2)

             CALL advance_dz( qp_half2 , 0.5 * dz , check_convergence )

             ! if the integration failed try with a different initial guess:
             ! use the solution from the whole step
             IF ( .NOT. check_convergence ) THEN

                qp_half2 = qp_full

                CALL perturbe_qp(qp_half2)

                CALL advance_dz( qp_half2 , 0.5 * dz , check_convergence )

             END IF

             ! if the integration failed again try with another initial guess:
             ! use a solution extrapolated from the first half step 
             IF ( .NOT. check_convergence ) THEN

                qp_half2 = qp_old + 0.50 * dz * ( qp_half - qp_old )

                CALL perturbe_qp(qp_half2)

                CALL advance_dz( qp_half2 , 0.5 * dz , check_convergence )

             END IF

          END IF

          IF ( verbose_level .GE. 1 ) THEN

             WRITE(*,*)''

             WRITE(*,*) '<<<<<<<<< check_convergence >>>>>>>> ',check_convergence

             READ(*,*)

          END IF
          
          IF ( check_convergence ) THEN
          
             ! -------- compare the solutions obtained with dz and twice dz/2 ---
             
             check_error = MAXVAL(ABS( qp_full(1:n_vars) -                      &
                  qp_half2(1:n_vars) ) / ( local_tol + local_tol *                &
                  MAX( ABS( qp_full(1:n_vars) ) ,                               &
                  ABS( qp_half2(1:n_vars) ) ) ) ) 

             IF ( verbose_level .GE. 1 ) THEN

                WRITE(*,*) 'check dz and dz/2 error',check_error

             END IF

             IF ( .NOT.shooting .AND. MAX( qp_half2(idx_p1) , qp_half2(idx_p2) )  &
                  .LT. p_out) THEN

                check_convergence = .FALSE.
                IF ( verbose_level .GE. 1 ) WRITE(*,*) 'pressure',              &
                     MAX( qp_half2(idx_p1) , qp_half2(idx_p2) )

             ELSE

                IF ( verbose_level .GE. 2 ) THEN
                   WRITE(*,*)''
                   WRITE(*,*) 'qp_half2'
                   WRITE(*,*) qp_half2
                   WRITE(*,*)''
                   WRITE(*,*) 'qp_full'
                   WRITE(*,*) qp_full
                   WRITE(*,*)''
                   WRITE(*,*) 'alfa_2',SUM(qp_half2(1:n_gas))
                   READ(*,*)

                END IF

             END IF

          END IF

          ! ---- Check if the fragmentation threshold is reached ---------------

          IF ( check_convergence .AND. EXPLOSIVE_FLAG ) THEN

             IF( fragmentation_model .EQ. 1 ) THEN

                alfa_2_half2 = SUM(qp_half2(idx_alfa_first:idx_alfa_last))
                alfa_2_qp = SUM(qp(idx_alfa_first:idx_alfa_last))

                ! Locate the change of drag regime on the accepted two-half-step
                ! solution. Reintegrate from the same upstream state at each trial.
                IF (check_error<1.D0 .AND. .NOT.fragmentation &
                     .AND. alfa_2_qp<frag_thr) THEN
                   IF (hleft==0.D0) gleft=alfa_2_qp-frag_thr
                   gnow=alfa_2_half2-frag_thr
                   IF (gnow>1.D-9 .OR. (hright>0.D0 .AND. gnow<=0.D0)) THEN
                      event_iter=event_iter+1
                      IF (event_iter>80) THEN
                         IF (present(sample)) THEN
                            extrap_flag=6
                            RETURN
                         END IF
                         ERROR STOP 'Fragmentation threshold not resolved'
                      END IF
                      IF (gnow>0.D0) THEN
                         hright=dz
                         gright=gnow
                      ELSE
                         hleft=dz
                         gleft=gnow
                      END IF
                      frac=MAX(0.1D0,MIN(0.9D0,-gleft/(gright-gleft)))
                      dz=hleft+frac*(hright-hleft)
                      fluxes_old=fluxes_temp
                      nh_terms_old=nh_terms_temp
                      CYCLE find_step_loop
                   END IF
                END IF
             END IF

             IF ( fragmentation_model .EQ. 3 ) THEN

                CALL phys_var_qp( r_qp = qp_full )
                CALL eos
                CALL mixture_viscosity

                mixture_viscosity_full = REAL( visc_mix )
		melt_viscosity_full = REAL( visc_melt )
                beta_c_tot_full = SUM(qp_full(idx_cry_first:idx_cry_last))
                !u_1_full = qp_full(idx_u1)

                !strain_rate_thr_full = 0.01D0 * ( 1.0D0 - beta_c_tot_full             &
		!     / max_packing_fraction )  elastic_modulus / melt_viscosity_full

		!STOP

             END IF

          END IF

          IF ( ( check_error .LT. 1.D0 ) .AND. ( check_convergence ) ) THEN

             ! --- if the error is small accept the solution obtained with dz/2
             ! --- and exit from the search loop

             ! First-order step doubling: local error scales approximately as dz**2.
             coeff_z=MIN(2.D0,0.85D0/SQRT(MAX(check_error,1.D-12)))

             ! evaluate the slope of the solution for the guess at the next step

             if (present(sample)) then
                call sample(zeta_old+dz*0.5d0,qp_half,fragmentation)
                call sample(zeta,qp_half2,fragmentation)
             end if
             qp = qp_half2
             dqp_dz = ( qp_half2 - qp_old ) / dz
             CALL phys_var_qp(qp)

             IF ( verbose_level .GE. 1 ) THEN

                WRITE(*,*) '::::::::: checks ok :::::::::'
                WRITE(*,*) 'zeta = ',zeta,' check_error = ',check_error,        &
                     ' coeff_z = ',coeff_z
                WRITE(*,*) ''
                WRITE(*,*) 'qp ='
                WRITE(*,*) qp
                WRITE(*,*) ''
                WRITE(*,*) 'alfa_2 =',SUM(qp(idx_alfa_first:idx_alfa_last)),    &
                     ' fragmentation = ', frag_eff, 'Mass flow rate = ',        &
                     REAL(rho_mix * u_mix)*pi*radius*radius
                WRITE(*,*)''
                READ(*,*)

             END IF

             EXIT find_step_loop

          ELSE

             ! --- if the error is big repeat the step with smaller dz

             hleft=0.D0
             hright=0.D0
             IF (reuse_mesh.AND.verbose_level>0) WRITE(*,*) "Refining reference grid",zeta_old,dz,check_error
             IF (check_convergence) THEN
                dz=dz*MAX(0.1D0,0.85D0/SQRT(check_error))
             ELSE
                dz=0.5D0*dz
             END IF
             proposed=dz
             fluxes_old = fluxes_temp
             nh_terms_old = nh_terms_temp

             IF ( verbose_level .GE. 1 ) WRITE(*,*) 'zeta_old',zeta_old,        &
                  'dz = ',dz

             IF ( dz .LT. 1E-20 ) THEN

                WRITE(*,*)'Convergence Error: dz too small'
                WRITE(*,*)'dz =', dz
                STOP

             END IF

          END IF

       END DO find_step_loop

       ! ---------- Write the output on file when the solution is found ---------

       ! Save the adaptive grid without changing the boundary test used
       ! during shooting. Prescribed-velocity runs retain their own test.
       IF (shooting.AND..NOT.reuse_mesh.AND..NOT.present(sample)) THEN
          node_count=node_count+1
          nodes(node_count)=zeta
          IF (hright>0.D0) THEN
             event_node=node_count
             event_step=proposed
          END IF
       ELSE IF (reuse_mesh.AND.hright>0.D0.AND.target==event_node) THEN
          target=target+1
       END IF
       IF (flag_output) CALL output_steady(zeta,qp,radius)

       ! ----- Update the integration step with the coefficient coeff_z ---------

       dz = MIN( coeff_z * dz , dz_max )

       ! ----- Evaluate some phys. variables to pass out of the subroutine ------

       r_alfa_2 = SUM(qp_half2(idx_alfa_first:idx_alfa_last))

       r_p_1 = qp(idx_p1)
       r_p_2 = qp(idx_p2)

       CALL phys_var_qp( r_qp = qp )
       CALL eos
       CALL sound_speeds( C_mix , mach ) 

       ! ------ Check if the extrapolated solution or the solution at zeta ------
       ! ------ reach the boundary conditions -----------------------------------

       CALL linear_extrapolation(zeta_old,qp_old,zeta,qp,extrap_z,extrap_z_p,   &
            extrap_z_mach,extrap_flag)

       IF ( extrap_flag .GT. 0 ) THEN

          increase_flow_rate = .FALSE.

          RETURN

       END IF

       ! ----- Check if the top is reached --------------------------------------

       IF ( zeta .GE. zN ) THEN

          increase_flow_rate = .TRUE.

          RETURN

       END IF

       ! ---- Check if the fragmentation threshold is reached -------------------

       IF ( EXPLOSIVE_FLAG ) THEN

          IF( fragmentation_model .EQ. 1 ) THEN

             alfa_2_qp = SUM(qp(idx_alfa_first:idx_alfa_last))

             IF ( ( alfa_2_qp .GT. frag_thr ) .AND.                                 &
                  ( .NOT. fragmentation ) )THEN

                frag_eff = 1.0D0
                fragmentation = .TRUE.

                IF (.NOT.present(sample)) WRITE(*,*) 'Fragmentation at z = ',zeta

             END IF

          END IF

       END IF

       ! ---- Check if the lateral degassing threshold is reached ---------------

       IF ( ( r_alfa_2 .GE. alfa2_lat_thr ) .AND.                               &
            ( lateral_degassing_flag ) .AND. ( .NOT.lateral_degassing ) ) THEN

          WRITE(*,*) 'Lateral degassing from z = ',zeta

       END IF

    END DO zeta_integration

  END SUBROUTINE integrate_equations

  !******************************************************************************
  !> \brief Solution preturbation
  !
  !> This subroutine perturbes the initial guess for the Newthon-Raphson method
  !> in order to improve the convergence.
  !> \param[in,out] qp           physical variables 
  !> \date 08/07/2013
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE perturbe_qp(qp)

    IMPLICIT NONE

    REAL*8, INTENT(INOUT) :: qp(n_vars)

    !Pressure phase 2 
    qp(idx_p2) = qp(idx_p2) + 1.D-2

    !Velocity phase 1 
    IF ( qp(idx_u1) - qp(idx_u2) .GT. -1D-7 )  THEN

       qp(idx_u2) = qp(idx_u2) * ( 1.0001D0 )

    END IF
    
  END SUBROUTINE perturbe_qp

  !******************************************************************************
  !> \brief Solution advance in space
  !
  !> This subroutine integrates the conservative variables in space from zeta to
  !> zeta+dz.
  !> \param[in,out]  qp                  actual physical variables
  !> \param[in]      dz                  integration step
  !> \param[out]     check_convergence   logical for convergence check
  !> \date 07/09/2012
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  ! Coupled Newton step with row scaling and componentwise stopping tests.
  ! Based on IMEX_SfloW2D_dev 8d7629f0, solve_newton_group / lnsrch.
  SUBROUTINE advance_dz(qp,dz,check_convergence)
    USE ieee_arithmetic, ONLY: ieee_is_finite
    IMPLICIT NONE
    REAL*8, INTENT(INOUT) :: qp(n_eqns)
    REAL*8, INTENT(IN) :: dz
    LOGICAL, INTENT(OUT) :: check_convergence
    REAL*8 :: scale_q(n_vars), x(n_vars), trial(n_vars), state(n_vars)
    REAL*8 :: jac(n_eqns,n_vars), f(n_eqns), ft(n_eqns), weights(n_eqns)
    REAL*8 :: row(n_eqns), tol(n_eqns), step(n_vars), floor_f(n_eqns)
    REAL*8 :: merit, alpha, base_norm, cap, correction(n_vars)
    INTEGER :: j, info, piv(n_eqns), back
    check_convergence=.FALSE.
    scale_q=1.d0
    DO j=1,n_vars
       IF (qp(j)/=0.d0) scale_q(j)=SCALE(1.d0,EXPONENT(MAX(ABS(qp(j)),TINY(1.d0)))-1)
    END DO
    x=qp/scale_q
    weights=1.d0
    CALL eval_f(x,scale_q,dz,weights,f,merit)
    IF (.NOT.ALL(ieee_is_finite(f))) RETURN
    DO nl_iter=1,max_nl_iter
       CALL eval_jacobian(x,scale_q,dz,weights,jac)
       IF (.NOT.ALL(ieee_is_finite(jac))) RETURN
       IF (nl_iter==1) THEN
          row=MAX(MAXVAL(ABS(jac),DIM=2),ABS(f),ABS(fluxes_old),TINY(1.d0))
          ! Equation units belong to fluxes, not primitive variables.
          tol=1.d-9*MAX(ABS(fluxes_old),MIN(ABS(f),row),1.d-10)
          ! Bound accumulated continuity residuals even on very fine grids.
          ! Allocate a relative budget proportional to the distance advanced.
          tol(idx_mix_mass_eqn)=MIN(1.d-11,1.d-8*dz/(zN-z0))* &
               MAX(ABS(fluxes_old(idx_mix_mass_eqn)),1.d-10)
       END IF
       IF (ALL(ABS(f)<=tol)) EXIT
       floor_f=MATMUL(ABS(jac),4.d0*SPACING(x))
       DO j=1,n_eqns
          jac(j,:)=jac(j,:)/row(j)
       END DO
       step=-f/row
       CALL dgesv(n_eqns,1,jac,n_eqns,piv,step,n_eqns,info)
       IF (info/=0 .OR. .NOT.ALL(ieee_is_finite(step))) RETURN
       IF (ALL(ABS(step)<=1.d-9*MAX(1.d0,ABS(x))).AND.ALL(ABS(f)<=tol+floor_f)) EXIT
       cap=100.d0*MAX(NORM2(x),DBLE(n_vars))
       alpha=1.d0
       IF (NORM2(step)>cap) alpha=cap/NORM2(step)
       base_norm=NORM2(f/row)
       DO back=0,45
          trial=x+alpha*step
          IF (ALL(trial==x)) RETURN
          state=trial*scale_q
          ! The optional melt components follow the lithics variable.
          IF (method_of_moments_flag) THEN
             IF (ANY(state(idx_components_first:idx_components_last)<0.d0)) THEN
                alpha=alpha*0.5d0
                CYCLE
             END IF
          END IF
          IF (ALL(ieee_is_finite(state)).AND.MINVAL(state(1:5))>0.d0.AND. &
              MINVAL(state(idx_xd_first:idx_cry_eqn_last))>=0.d0.AND. &
              SUM(state(idx_alfa_first:idx_alfa_last))<1.d0.AND. &
              SUM(state(idx_alfa_first:idx_alfa_last))>0.d0) THEN
             CALL eval_f(trial,scale_q,dz,weights,ft,merit)
             IF (ALL(ieee_is_finite(ft))) THEN
                IF (ALL(ABS(ft)<=tol).OR.NORM2(ft/row)<base_norm*SQRT(1.d0-2.d-4*alpha)) EXIT
                ! For stiff source terms, test contraction in scaled state space
                ! using the same LU factors as the Newton correction.
                correction=ft/row
                CALL dgetrs('N',n_eqns,1,jac,n_eqns,piv,correction,n_eqns,info)
                IF (info==0.AND.NORM2(correction)<(1.d0-0.1d0*alpha)*NORM2(step)) EXIT
             END IF
          END IF
          alpha=alpha*0.5d0
       END DO
       IF (back>45) RETURN
       x=trial
       f=ft
       IF (ALL(ABS(f)<=tol)) EXIT
    END DO
    IF (nl_iter>max_nl_iter) RETURN
    qp=x*scale_q
    check_convergence=.TRUE.
  END SUBROUTINE advance_dz


  !******************************************************************************
  !> \brief Nonlinear function evaluation
  !
  !> This subroutine evaluates the residual of the nonlinear functions obtained 
  !> from the integration in space of the steady equations.
  !> \param[in]  qp_rel       actual physical variables
  !> \param[in]  qp_org       actual physical variables
  !> \param[in]  dz           integration step
  !> \param[in]  coeff_f      weighting coefficients
  !> \param[out] right_term   array of residuals
  !> \param[out] scal_f       magnitude of the array of residuals
  !> \date 07/09/2012
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE eval_f( qp_rel , qp_org , dz , coeff_f , right_term  , scal_f )

    USE equations, ONLY : eval_fluxes_qp
    USE equations, ONLY : eval_nonhyperbolic_terms_qp

    USE parameters, ONLY : alfa_impl

    IMPLICIT NONE

    REAL*8, INTENT(IN) :: qp_rel(:)
    REAL*8, INTENT(IN) :: qp_org(:)
    REAL*8, INTENT(IN) :: dz
    REAL*8, INTENT(IN) :: coeff_f(:)
    REAL*8, INTENT(OUT) :: right_term(:)
    REAL*8, INTENT(OUT) :: scal_f

    REAL*8 :: qp(n_vars)
    REAL*8 :: fluxes(n_eqns)
    REAL*8 :: nh_terms(n_eqns)


    qp = qp_rel * qp_org

    CALL eval_fluxes_qp( r_qp=qp , r_flux=fluxes)

    CALL eval_nonhyperbolic_terms_qp( r_qp = qp , r_nh_term_impl = nh_terms )
    ! correction for isothermal model


    !WRITE(*,*) 'fluxes'
    !WRITE(*,*) fluxes

    !WRITE(*,*) 'nh_terms'
    !WRITE(*,*) nh_terms
    !READ(*,*)

    IF ( isothermal ) THEN

       fluxes(idx_mix_engy_eqn) = qp(idx_T)
       nh_terms(idx_mix_engy_eqn) = 0.D0
       right_term(idx_mix_engy_eqn) = fluxes(idx_mix_engy_eqn)                  &
            - fluxes_old(idx_mix_engy_eqn)

    END IF

    right_term = ( fluxes - fluxes_old ) - dz * ( alfa_impl * nh_terms          &
         + ( 1.d0 - alfa_impl ) * nh_terms_old )     
    
    right_term = right_term * coeff_f

    IF ( verbose_level .GE. 3 ) THEN

       WRITE(*,*) 'eval_f'
       WRITE(*,*) 'fluxes',REAL(fluxes)
       WRITE(*,*) 'fluxes_old',REAL(fluxes_old)
       WRITE(*,*) 'nh_terms',REAL(nh_terms)
       WRITE(*,*) 'nh_terms_old',REAL(nh_terms_old)
       READ(*,*)

    END IF
    
    scal_f = 0.5D0 * DOT_PRODUCT( right_term , right_term )

  END SUBROUTINE eval_f

  !******************************************************************************
  !> \brief Jacobian evaluation
  !
  !> This subroutine evaluates with a complex step derivative procedure the 
  !> Jacobian of the nonlinear system obtained from the integration in space of 
  !> the steady equations.
  !> \param[in]  qp_rel       actual physical variables
  !> \param[in]  qp_org       actual physical variables
  !> \param[in]  dz           integration step
  !> \param[in]  coeff_f      weighting coefficients
  !> \param[out] left_matrix  Jacobian matrix
  !> \date 07/09/2012
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE eval_jacobian( qp_rel , qp_org , dz , coeff_f , left_matrix)

    ! external procedures
    USE equations, ONLY : eval_fluxes_qp
    USE equations, ONLY : eval_nonhyperbolic_terms_qp

    USE parameters, ONLY : alfa_impl

    IMPLICIT NONE

    REAL*8, INTENT(IN) :: qp_rel(n_vars)
    REAL*8, INTENT(IN) :: qp_org(n_vars)
    REAL*8, INTENT(IN) :: dz
    REAL*8, INTENT(IN) :: coeff_f(n_eqns)
    REAL*8, INTENT(OUT) :: left_matrix(n_eqns,n_eqns)

    REAL*8 :: h

    REAL*8 :: qp(n_vars)
    COMPLEX*16 :: qp_cmplx(n_eqns)
    COMPLEX*16 :: fluxes_cmplx(n_eqns)
    COMPLEX*16 :: nh_terms_cmplx(n_eqns)

    REAL*8 :: Jacob_fluxes(n_eqns,n_eqns)
    REAL*8 :: Jacob_nh(n_eqns,n_eqns)

    INTEGER :: i

    h = n_eqns * epsilon(1.d0)

    qp = qp_rel * qp_org

    qp_cmplx(1:n_eqns) = DCMPLX( qp(1:n_eqns) , 0.D0 )

    DO i=1,n_vars

       qp_cmplx(i) = DCMPLX( qp_rel(i) , h ) * qp_org(i)

       CALL eval_fluxes_qp( c_qp=qp_cmplx , c_flux=fluxes_cmplx )
       CALL eval_nonhyperbolic_terms_qp( c_qp = qp_cmplx , c_nh_term_impl =     &
            nh_terms_cmplx )

       IF ( isothermal ) THEN

          fluxes_cmplx(idx_mix_engy_eqn) = qp_cmplx(idx_T)
          nh_terms_cmplx(idx_mix_engy_eqn) = DCMPLX( 0.D0 , 0.D0)

       END IF

       Jacob_fluxes(1:n_eqns,i) = DIMAG(fluxes_cmplx) / h
       Jacob_nh(1:n_eqns,i) = DIMAG(nh_terms_cmplx) / h

       Jacob_fluxes(1:n_eqns,i) = Jacob_fluxes(1:n_eqns,i) * coeff_f
       Jacob_nh(1:n_eqns,i) = Jacob_nh(1:n_eqns,i) * coeff_f

       qp_cmplx(i) = DCMPLX( qp(i) , 0.D0 )

    END DO

    left_matrix = Jacob_fluxes - dz * alfa_impl * Jacob_nh

  END SUBROUTINE eval_jacobian

  !******************************************************************************
  !> \brief Linear extrapolation of the solution
  !
  !> This subroutine extrapolate linearly some primitive variables of the 
  !> solution to find where the boundary conditions are reached (below or above
  !> the vent).
  !> \param[in]  zeta_old     zeta at the previous step
  !> \param[in]  qp_old       physical variables at the previous step
  !> \param[in]  zeta         actual zeta
  !> \param[in]  qp           physical conservative variables
  !> \param[out] extrap_z     zeta at which the boundary condition is reached
  !> \param[out] extrap_z_p     zeta at which the boundary condition is reached
  !> \param[out] extrap_z_mach     zeta at which the boundary condition is reached
  !> \param[out] extrap_flag  flag for the boundary condition reached first 
  !> \date 07/09/2012
  !> @author 
  !> Mattia de' Michieli Vitturi
  !******************************************************************************

  SUBROUTINE linear_extrapolation(zeta_old,qp_old,zeta,qp,extrap_z,extrap_z_p,  &
       extrap_z_mach,extrap_flag)

    ! external procedures
    USE constitutive, ONLY : eos , alfa_2
    USE constitutive, ONLY : sound_speeds
    USE equations, ONLY : phys_var_qp
    
    ! external variables
    USE constitutive, ONLY : x_d_md, x_ex_dis_in
    USE init, ONLY : p1_in , p2_in

    IMPLICIT NONE

    REAL*8, INTENT(IN) :: zeta_old
    REAL*8, INTENT(IN) :: qp_old(n_eqns)
    REAL*8, INTENT(IN) :: zeta
    REAL*8, INTENT(IN) :: qp(n_eqns)

    REAL*8, INTENT(OUT) :: extrap_z
    REAL*8, INTENT(OUT) :: extrap_z_p
    REAL*8, INTENT(OUT) :: extrap_z_mach
    INTEGER, INTENT(OUT) :: extrap_flag

    REAL*8 :: r_p_2 , r_p_2_old
    REAL*8 :: r_p_1 , r_p_1_old
    REAL*8 :: mach , mach_old

    REAL*8 :: C_mix

    REAL*8 :: p_check

    REAL*8 :: extrap_z_2 
    REAL*8 :: extrap_z_1

    REAL*8 :: coeff_p_1 , coeff_p_2

    REAL*8 :: p_out_1 , p_out_2

    REAL*8 :: eps_extrap

    REAL*8 :: r_alfa_2

    eps_extrap = 1.D-10

    extrap_flag = 0
    extrap_z_p = zeta
    extrap_z_mach = zeta

    !--- check on small values of the phisical variables ------------------------

    r_p_1 = qp(idx_p1)
    r_p_2 = qp(idx_p2)

    IF ( qp(n_vars) .GT. 0.D0 ) THEN

       p_out_1 = p_out
       p_out_2 = p_out

    ELSE

       p_out_1 = p_out
       p_out_2 = p_out

    END IF

    CALL phys_var_qp( r_qp = qp )
    CALL eos
    CALL sound_speeds(C_mix,mach) 



    IF ( verbose_level .GT. 1 ) THEN

       WRITE(*,*) 'p1,p2,mach',r_p_1,r_p_2,mach

    END IF

    ! ---- Check if the solution at zeta has already reached a boundary condition

    p_check = MIN(r_p_2,r_p_1)

    r_alfa_2 = REAL(alfa_2)

    IF ( ( r_p_1 .LT. p_out_1 ) .OR. ( r_p_2 .LT. p_out_2 ) .OR.                &
         ( mach .GT. 1.d0 ) ) THEN

       IF ( verbose_level .GE. -1 ) THEN

          WRITE(*,*) 'Boundary conditions before the top' 
          WRITE(*,*) 'z = ',zeta,'Pressures = ',r_p_1,r_p_2
          WRITE(*,*) 'Mach =',mach

       END IF

       extrap_z = zeta
       extrap_flag = 4

       RETURN

    END IF

    IF ( r_alfa_2 .GE. 1.D0 ) THEN
       
       IF ( verbose_level .GE. -1 ) THEN
          
          WRITE(*,*) 'Boundary conditions before the top' 
          WRITE(*,*) 'z = ',zeta,'alfa gas = ',r_alfa_2
                    
       END IF
       
       extrap_z = zeta
       extrap_flag = 4
       
       RETURN
       
    END IF

    IF ( (ABS(zeta - zeta_old) .LT. 1E-11) .AND.                                &
         (r_p_1 .LT. 1.0E+6) ) THEN

       IF ( verbose_level .GE. -1 ) THEN

          WRITE(*,*) 'Pressure Conditions reached before the exit' 

       END IF

       extrap_z = zeta
       extrap_flag = 5

       RETURN

    END IF

    IF ( (ABS(zeta - zeta_old) .LT. 1E-6) .AND.        &
         ( SUM(REAL(x_d_md)) .LT. SUM(x_ex_dis_in) ) ) THEN

       IF ( verbose_level .GE. -1 ) THEN

          WRITE(*,*) 'Small step with dissolved gas below inlet value (z, dz)',zeta,zeta-zeta_old

       END IF

       extrap_z = zeta
       extrap_flag = 6

       RETURN

    END IF

    ! --------------------------------------------------------------------------

    r_p_1_old = qp_old(idx_p1)
    r_p_2_old = qp_old(idx_p2)

    CALL phys_var_qp( r_qp = qp_old )
    CALL eos
    CALL sound_speeds(C_mix,mach_old) 

    ! ---- gas pressure extrapolation -------------------------------------------
    IF ( r_p_2 - r_p_2_old .LT. 0.d0 ) THEN

       extrap_z_2 = zeta_old - ( zeta - zeta_old ) / ( r_p_2 - r_p_2_old) *     &
            ( r_p_2_old )

       IF ( verbose_level .GE. 1 ) THEN
          
          WRITE(*,*) 'gas pressure extrapolation'
          WRITE(*,*) 'extrap_z_2 =',extrap_z_2,r_p_2

       END IF

    ELSE

       extrap_z_2 = zN

    END IF

    ! --- liquid pressure extrapolation -----------------------------------------
    IF ( r_p_1 - r_p_1_old .LT. 0.d0 ) THEN

       extrap_z_1 = zeta_old + ( zeta - zeta_old ) / ( r_p_1 - r_p_1_old) *     &
            ( p_out_1 - r_p_1_old )

       IF ( verbose_level .GE. 1 ) THEN
          
          WRITE(*,*) 'liquid pressure extrapolation'
          WRITE(*,*) 'extrap_z_1 =',extrap_z_1,r_p_1

       END IF

    ELSE

       extrap_z_1 = zN

    END IF

    extrap_z_p = MIN( extrap_z_1 , extrap_z_2 )

    ! --- Mach number extrapolation ---------------------------------------------
    IF ( mach - mach_old .GT. 0.D0 ) THEN

       extrap_z_mach = zeta_old + ( zeta - zeta_old ) / ( mach - mach_old ) *   &
            ( 1.d0 - mach_old )

       IF ( verbose_level .GE. 1 ) THEN

          WRITE(*,*) 'Mach number extrapolation'
          WRITE(*,*) 'extrap_z_mach',extrap_z_mach,mach

       END IF

    ELSE

       extrap_z_mach = zN

    END IF

    ! ---------------------------------------------------------------------------
    ! If the top is reached without fulfilling the boundary conditions then save
    ! the extrapolated point at which the condition is satisfied

    IF ( zeta .EQ. zN ) THEN

       IF ( extrap_z_1 .GT. zN ) extrap_z_p = extrap_z_1

       IF ( extrap_z_2 .GT. zN ) extrap_z_p = MIN( extrap_z_p , extrap_z_2 )

       extrap_z = extrap_z_p

       IF ( extrap_z_mach .GT. zN ) THEN

          extrap_z = MIN( extrap_z_p , extrap_z_mach )
          extrap_flag = -3

       END IF

       RETURN

    END IF

    ! --- Check on the extrapolated values --------------------------------------

    IF ( ( extrap_z_mach - zeta  ) * ( 1.D0 - mach ) .LT. eps_extrap ) THEN

       IF ( extrap_z_mach .LT. zN ) THEN 

          extrap_z = extrap_z_mach
          extrap_flag = 3

          RETURN

       END IF

    END IF

    coeff_p_1 = ( p1_in - r_p_1 ) / ( p1_in - p_out_1 )

    IF ( ( extrap_z_1 - zeta  ) * ( 1.D0 - coeff_p_1 ) .LT. eps_extrap ) THEN

       IF ( extrap_z_1 .LT. zN ) THEN

          extrap_z = extrap_z_1
          extrap_flag = 1

          RETURN

       END IF

    END IF

    coeff_p_2 = ( r_p_2 - p2_in ) / ( p_out_2 - p2_in )

    IF ( ( extrap_z_2 - zeta  ) * ( 1.D0 - coeff_p_2 ) .LT. eps_extrap ) THEN

       IF ( extrap_z_2 .LT. zN ) THEN

          extrap_z = extrap_z_2
          extrap_flag = 2

          RETURN

       END IF

    END IF

  END SUBROUTINE linear_extrapolation

END MODULE steady_solver
