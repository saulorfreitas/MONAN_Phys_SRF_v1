! Buoyx transport is compiled separately from the MPAS time integration module.
#ifdef MPAS_OPENACC
#define MPAS_ACC_TIMER_START(X) call mpas_timer_start(X)
#define MPAS_ACC_TIMER_STOP(X) call mpas_timer_stop(X)
#else
#define MPAS_ACC_TIMER_START(X)
#define MPAS_ACC_TIMER_STOP(X)
#endif

module mpas_atm_buoyx_transport
   use mpas_derived_types
   use mpas_pool_routines
   use mpas_kind_types
   use mpas_constants
   use mpas_dmpar
   use mpas_timer
   use mpas_atm_boundaries, only : nSpecZone, nRelaxZone
   implicit none
   private
   public :: atm_advance_scalars_work_coldpool, atm_advance_scalars_mono_work_coldpool

   abstract interface
      subroutine halo_exchange_routine(domain, halo_group, ierr)
         use mpas_derived_types, only : domain_type
         type (domain_type), intent(inout) :: domain
         character(len=*), intent(in) :: halo_group
         integer, intent(out), optional :: ierr
      end subroutine halo_exchange_routine
   end interface

contains

   !-----------------------------------------------------------------------
   !  routine atm_advance_scalars_work_coldpool
   !
   !> \brief Integrate scalar equations - explicit transport plus other tendencies
   !> \date 18 November 2014
   !> \details
   !>  This transport routine is similar to the original atm_advance_scalars, except
   !>  it also advances (re-integrates) the density.  This re-integration allows the scalar
   !>  transport routine to use a different timestep than the dry dynamics, and also makes
   !>  possible a spatial splitting of the scalar transport integration (and density
   !>  integration).  The current integration is, however, not spatially split.
   !>
   !>  WCS 18 November 2014
   !>
   !>  Input: s - current model state, 
   !>             including tendencies from sources other than resolved transport.
   !>         grid - grid metadata
   !>
   !>  input scalars in state are uncoupled (i.e. not mulitplied by density)
   !>
   !>  Output: updated uncoupled scalars (scalars in state).
   !>  Note: scalar tendencies are also modified by this routine.
   !>
   !>  This routine DOES NOT apply any positive definite or monotonic renormalizations.
   !>
   !>  The transport scheme is from Skamarock and Gassmann MWR 2011.
   !
   !-----------------------------------------------------------------------
   subroutine atm_advance_scalars_work_coldpool(nCells, num_scalars, dt, &
             edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_new, &
             uhAvg, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, &
             nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
             advance_density,index_buoyx,config_apply_lbcs)

      use mpas_atm_dimensions, only : nVertLevels

      implicit none

      integer, intent(in) :: index_buoyx      !-srf
      logical, intent(in) :: config_apply_lbcs
      integer, intent(in) :: nCells           ! for allocating stack variables
      integer, intent(in) :: nEdges            ! for allocating stack variables
      integer, intent(in) :: num_scalars
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, intent(in) :: rk_step, config_time_integration_order
      logical, intent(in) :: advance_density
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalar_old
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalar_new
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: scalar_tend_save
      real (kind=RKIND), dimension(:,:), intent(in) :: rho_zz_old
      real (kind=RKIND), dimension(:,:), intent(in) :: uhAvg, rho_zz_new
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge
      integer, dimension(:,:), intent(in) :: cellsOnEdge
      integer, dimension(:,:), intent(in) :: advCellsForEdge, edgesOnCell
      integer, dimension(:), intent(in) :: nAdvCellsForEdge, nEdgesOnCell
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_coefs_3rd, edgesOnCell_sign
      real (kind=RKIND), dimension(:), intent(in) :: fnm, fnp, rdnw
      real (kind=RKIND), intent(in) :: coef_3rd_order
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nEdges+1), intent(inout) :: horiz_flux_arr
      real (kind=RKIND), dimension(:), intent(in) :: invAreaCell
      integer, dimension(:), intent(in) :: bdyMaskCell, bdyMaskEdge ! regional_MPAS addition

      integer :: i, j, iCell, iAdvCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: rho_zz_new_inv

      real (kind=RKIND) :: scalar_weight


      real (kind=RKIND), dimension(nVertLevels,10) :: scalar_weight2
      integer, dimension(10) :: ica

      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3

      logical :: local_advance_density

      real (kind=RKIND) :: weight_time_old, weight_time_new
      real (kind=RKIND), dimension(num_scalars,nVertLevels) :: scalar_tend_column  ! local storage to accumulate tendency
      real (kind=RKIND) :: u_direction, u_positive, u_negative

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

!-srf 
      !print*,'atm_advance_scalars_work_coldpool : index_buoyx',index_buoyx
!-srf

      local_advance_density = advance_density

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !


      !  horiz_flux_arr stores the value of the scalar at the edge.
      !  a better name perhaps would be scalarEdge

      !  weights for the time interpolation of the input density
      !
      if (.not. advance_density ) then
         weight_time_new = 1.
      else
         if((rk_step == 1) .and. config_time_integration_order == 3) weight_time_new = 1./3
         if((rk_step == 1) .and. config_time_integration_order == 2) weight_time_new = 1./2
         if(rk_step == 2) weight_time_new = 1./2
         if(rk_step == 3) weight_time_new = 1.
      end if
      weight_time_old = 1. - weight_time_new


      MPAS_ACC_TIMER_START('atm_advance_scalars [ACC_data_xfer]')
      !$acc enter data copyin(uhAvg, scalar_new)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars [ACC_data_xfer]')

      !$acc parallel async
      !$acc loop gang worker private(scalar_weight2, ica)
      do iEdge=edgeStart,edgeEnd

         if ((.not.config_apply_lbcs) &
             .or. (bdyMaskEdge(iEdge) < nRelaxZone-1)) then  ! full flux calculation

         select case(nAdvCellsForEdge(iEdge))

         case(10)

            !$acc loop vector collapse(2)
            do j=1,10
               do k=1,nVertLevels
                  scalar_weight2(k,j) = adv_coefs(j,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(j,iEdge)
               end do
            end do

            !$acc loop vector
            do j=1,10
               ica(j) = advCellsForEdge(j,iEdge)
            end do

            !$acc loop vector collapse(2)
            do k = 1,nVertLevels
               do iScalar=index_buoyx,index_buoyx
                  horiz_flux_arr(iScalar,k,iEdge) = &
                       scalar_weight2(k,1)  * scalar_new(iScalar,k,ica(1)) + &
                       scalar_weight2(k,2)  * scalar_new(iScalar,k,ica(2)) + &
                       scalar_weight2(k,3)  * scalar_new(iScalar,k,ica(3)) + &
                       scalar_weight2(k,4)  * scalar_new(iScalar,k,ica(4)) + &
                       scalar_weight2(k,5)  * scalar_new(iScalar,k,ica(5)) + &
                       scalar_weight2(k,6)  * scalar_new(iScalar,k,ica(6)) + &
                       scalar_weight2(k,7)  * scalar_new(iScalar,k,ica(7)) + &
                       scalar_weight2(k,8)  * scalar_new(iScalar,k,ica(8)) + &
                       scalar_weight2(k,9)  * scalar_new(iScalar,k,ica(9)) + &
                       scalar_weight2(k,10) * scalar_new(iScalar,k,ica(10))
               end do
            end do

         case default

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=index_buoyx,index_buoyx
                  horiz_flux_arr(iScalar,k,iEdge) = 0.0_RKIND
               end do
            end do

            !$acc loop seq
            do j=1,nAdvCellsForEdge(iEdge)
               iAdvCell = advCellsForEdge(j,iEdge)

               !$acc loop vector collapse(2)
               do k=1,nVertLevels
                  do iScalar=index_buoyx,index_buoyx
                     scalar_weight = adv_coefs(j,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(j,iEdge)
                     horiz_flux_arr(iScalar,k,iEdge) = horiz_flux_arr(iScalar,k,iEdge) &
                                                     + scalar_weight * scalar_new(iScalar,k,iAdvCell)
                  end do
               end do
            end do

         end select

         else if(config_apply_lbcs &
                 .and. (bdyMaskEdge(iEdge) >= nRelaxZone-1) &
                 .and. (bdyMaskEdge(iEdge) <= nRelaxZone)) then

          !  upwind flux evaluation for outermost 2 edges in specified zone
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=index_buoyx,index_buoyx
                  u_direction = sign(0.5_RKIND,uhAvg(k,iEdge))
                  u_positive = dvEdge(iEdge)*abs(u_direction + 0.5_RKIND)
                  u_negative = dvEdge(iEdge)*abs(u_direction - 0.5_RKIND)
                  horiz_flux_arr(iScalar,k,iEdge) = u_positive*scalar_new(iScalar,k,cell1) + u_negative*scalar_new(iScalar,k,cell2)
               end do
            end do

          end if ! end of regional MPAS test
      end do
      !$acc end parallel

!$OMP BARRIER

      !
      ! scalar update, for each column sum fluxes over horizontal edges, add physics tendency,
      ! and add vertical flux divergence in update.
      !
      
      MPAS_ACC_TIMER_START('atm_advance_scalars [ACC_data_xfer]')
#ifndef DO_PHYSICS
      !$acc enter data create(scalar_tend_save)
#else
      !$acc enter data copyin(scalar_tend_save)
#endif
      !$acc enter data copyin(scalar_old, rho_zz_old, rho_zz_new)
      !$acc enter data create(scalar_tend_column)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars [ACC_data_xfer]')

      !$acc parallel wait
      !$acc loop gang worker private(scalar_tend_column)
      do iCell=cellSolveStart,cellSolveEnd

         if(bdyMaskCell(iCell) <= nRelaxZone) then  ! specified zone for regional_MPAS is not updated in this routine

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
            do iScalar=index_buoyx,index_buoyx
               scalar_tend_column(iScalar,k) = 0.0_RKIND

#ifndef DO_PHYSICS
               scalar_tend_save(iScalar,k,iCell) = 0.0_RKIND  !  testing purposes - we have no sources or sinks
#endif
            end do
            end do

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               ! here we add the horizontal flux divergence into the scalar tendency.
               ! note that the scalar tendency is modified.
               !$acc loop vector collapse(2)
               do k=1,nVertLevels
                  do iScalar=index_buoyx,index_buoyx
                        scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) &
                               - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge)*horiz_flux_arr(iScalar,k,iEdge)
                  end do
               end do
               
            end do

            !$acc loop vector collapse(2)
            do k=1,nVertLevels
               do iScalar=index_buoyx,index_buoyx
                     scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) * invAreaCell(iCell) &
                                                   + scalar_tend_save(iScalar,k,iCell)
               end do
            end do
  
! Buoyx cold-pool transport has zero vertical flux.

         !$acc loop vector collapse(2)
         do k=1,nVertLevels
            do iScalar=index_buoyx,index_buoyx
               rho_zz_new_inv = 1.0_RKIND / (weight_time_old*rho_zz_old(k,iCell) + weight_time_new*rho_zz_new(k,iCell))
               scalar_new(iScalar,k,iCell) = (   scalar_old(iScalar,k,iCell)*rho_zz_old(k,iCell) &
                     + dt*( scalar_tend_column(iScalar,k) ) ) * rho_zz_new_inv
            end do
         end do

        end if ! specified zone regional_MPAS test

      end do
      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_advance_scalars [ACC_data_xfer]')
      !$acc exit data copyout(scalar_new)
      !$acc exit data delete(scalar_tend_column, uhAvg, scalar_old, &
      !$acc                  rho_zz_old, rho_zz_new, scalar_tend_save)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars [ACC_data_xfer]')

   end subroutine atm_advance_scalars_work_coldpool


   !-----------------------------------------------------------------------
   !  routine atm_advance_scalars_mono_work_coldpool
   !
   !> \brief Integrate scalar equations - transport plus other tendencies
   !> \date 18 November 2014
   !> \details
   !>  This transport routine is similar to the original atm_advance_scalars_mono_work,
   !>  except it also advances (re-integrates) the density.  This re-integration allows
   !>  the scalar transport routine to use a different timestep than the dry dynamics,
   !>  and also makes possible a spatial splitting of the scalar transport integration
   !>  (and density integration).  The current integration is, however, not spatially split.
   !>
   !>  WCS 18 November 2014
   !>
   !>
   !>  Input: s - current model state, 
   !>             including tendencies from sources other than resolved transport.
   !>         grid - grid metadata
   !>
   !>  input scalars in state are uncoupled (i.e. not mulitplied by density)
   !>
   !>  Output: updated uncoupled scalars (scalars in s_new).
   !>  Note: scalar tendencies are also modified by this routine.
   !>
   !>  This routine DOES apply positive definite or monotonic renormalizations.
   !>
   !>  The transport scheme is from Skamarock and Gassmann MWR 2011.
   !>
   !>  The positive-definite or monotonic renormalization is from Zalesak JCP 1979
   !>  as used in the RK3 scheme as described in Wang et al MWR 2009
   !
   !-----------------------------------------------------------------------
   subroutine atm_advance_scalars_mono_work_coldpool(field_name, block, state, nCells, nEdges, num_scalars, dt, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, &
                                   coef_3rd_order, nCellsSolve, uhAvg, scalar_tend, rho_zz_old, &
                                   rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, &
                                   edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, &
                                   advCellsForEdge, adv_coefs, adv_coefs_3rd, scalar_old, scalar_new, s_max, s_min, &
                                   wdtn, scale_arr, flux_arr, flux_upwind_tmp, flux_tmp, &
                                   bdyMaskCell, bdyMaskEdge, &
                                   exchange_halo_group, advance_density, rho_zz_int,index_buoyx,config_apply_lbcs)

      use mpas_atm_dimensions, only : nVertLevels

      implicit none

      character(len=*), intent(in) :: field_name
      type (block_type), intent(inout), target :: block
      type (mpas_pool_type), intent(inout) :: state
      integer, intent(in) :: index_buoyx      !--srf
      logical, intent(in) :: config_apply_lbcs
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nEdges           ! for allocating stack variables
      integer, intent(in)                  :: num_scalars
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      procedure (halo_exchange_routine) :: exchange_halo_group
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(:,:), intent(inout), optional :: rho_zz_int

      integer :: ii,jj
      integer, dimension(10) :: ica
      real (kind=RKIND), dimension(10,2) :: swa

      integer :: i, iCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: flux, scalar_weight

      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: scalar_tend
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: uhAvg
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: rho_zz_old, rho_zz_new
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invAreaCell
      integer, dimension(:,:), intent(in) :: cellsOnEdge, cellsOnCell, edgesOnCell
      integer, dimension(:) :: bdyMaskCell, bdyMaskEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign

      integer, dimension(:,:), intent(in) :: advCellsForEdge
      integer, dimension(:), intent(in) :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_coefs_3rd
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1), intent(inout) :: scalars_old, scalars_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: scalar_old, scalar_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: s_max, s_min
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: wdtn
      real (kind=RKIND), dimension(nVertLevels,2,nCells+1), intent(inout) :: scale_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_upwind_tmp, flux_tmp
      type (field3DReal), pointer :: scalars_old_field

      integer, parameter :: SCALE_IN = 1, SCALE_OUT = 2

      integer, intent(in) :: nCellsSolve
#ifdef DEBUG_TRANSPORT
      integer :: icellmax, kmax
#endif

      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fnm, fnp, rdnw
      integer, dimension(:), intent(in) :: nEdgesOnCell
      real (kind=RKIND), intent(in) :: coef_3rd_order


      real (kind=RKIND), dimension(nVertLevels) :: flux_upwind_arr
      real (kind=RKIND) :: flux3, flux4, flux_upwind
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3
#ifdef DEBUG_TRANSPORT
      real (kind=RKIND) :: scmin,scmax
#endif
      real (kind=RKIND) :: scale_factor

      logical :: local_advance_density

      real (kind=RKIND), parameter :: eps=1.e-20

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

!-srf 
      !print*,'atm_advance_scalars_work_mono_coldpool : index_buoyx',index_buoyx
!-srf
      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      call mpas_pool_get_field(state, 'scalars', scalars_old_field, 1)

      !  for positive-definite or monotonic option, we first update scalars using the tendency from sources other than
      !  the resolved transport (these should constitute a positive definite update).  
      !  Note, however, that we enforce positive-definiteness in this update.
      !  The transport will maintain this positive definite solution and optionally, shape preservation (monotonicity).


      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      !$acc data present(nEdgesOnCell, edgesOnCell, edgesOnCell_sign, &
      !$acc              invAreaCell, cellsOnCell, cellsOnEdge, nAdvCellsForEdge, &
      !$acc              advCellsForEdge, adv_coefs, adv_coefs_3rd, dvEdge, bdyMaskCell)

#ifdef DO_PHYSICS
      !$acc enter data copyin(scalar_tend)
#else
      !$acc enter data create(scalar_tend)
#endif
      if (local_advance_density) then
         !$acc enter data copyin(rho_zz_int)
      end if
      !$acc enter data copyin(scalars_old, rho_zz_old, rdnw, uhAvg)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

      !$acc parallel

      !$acc loop gang worker
      do iCell=cellSolveStart,cellSolveEnd

          !$acc loop vector collapse(2)
          do k = 1,nVertLevels
             do iScalar=index_buoyx,index_buoyx

#ifndef DO_PHYSICS
!TBH:  Michael, would you please check this change?  Our test uses -DDO_PHYSICS
!TBH:  so this code is not executed.  The change avoids redundant work.  
                scalar_tend(iScalar,k,iCell) = 0.0_RKIND  !  testing purposes - we have no sources or sinks
#endif
                scalars_old(iScalar,k,iCell) = scalars_old(iScalar,k,iCell)+dt*scalar_tend(iScalar,k,iCell) / rho_zz_old(k,iCell)
                scalar_tend(iScalar,k,iCell) = 0.0_RKIND
         end do
      end do

      end do

      !$acc end parallel

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      !$acc exit data copyout(scalar_tend)

      !$acc update self(scalars_old)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

!$OMP BARRIER
!$OMP MASTER
      call exchange_halo_group(block % domain, 'dynamics:'//trim(field_name)//'_old')
!$OMP END MASTER
!$OMP BARRIER

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      !$acc update device(scalars_old)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !

      if (local_advance_density) then
         if (.not.present(rho_zz_int)) then
            call mpas_log_write('Error: rho_zz_int not supplied to atm_advance_scalars_mono_work( ) when advance_density=.true.', messageType=MPAS_LOG_CRIT)
         end if

         !$acc parallel

         !  begin with update of density

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = 0.0_RKIND
            end do

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
   
               !$acc loop vector
               do k=1,nVertLevels
                  rho_zz_int(k,iCell) = rho_zz_int(k,iCell) - edgesOnCell_sign(i,iCell) &
                                                            * uhAvg(k,iEdge) * dvEdge(iEdge) * invAreaCell(iCell)
               end do
               
            end do
         end do

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = rho_zz_old(k,iCell) + dt*(rho_zz_int(k,iCell) - rdnw(k)*(0.0_RKIND-0.0_RKIND))
            end do
         end do

         !$acc end parallel

!$OMP BARRIER

      end if

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      if (.not. local_advance_density) then
         !$acc enter data copyin(rho_zz_new)
      end if
      !$acc enter data copyin(scalars_new)
      !$acc enter data create(scale_arr)
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

      do iScalar=index_buoyx,index_buoyx
         !srf 
         !!print*,'scalars',iScalar,maxval(scalars_new(iScalar,:,:))
         !
         !$acc parallel
     
         !$acc loop gang worker
         do iCell=cellStart,cellEnd

            !$acc loop vector
            do k=1,nVertLevels
               scalar_old(k,iCell) = scalars_old(iScalar,k,iCell)
               scalar_new(k,iCell) = scalars_new(iScalar,k,iCell)
            end do
         end do

! ***** TEMPORARY TEST ******* WCS 20161012
#ifndef MPAS_OPENACC
         do k=1,nVertLevels
               scalar_old(k,nCells+1) = 0.0_RKIND
               scalar_new(k,nCells+1) = 0.0_RKIND
         end do
#endif

         !$acc end parallel

!$OMP BARRIER

#ifdef DEBUG_TRANSPORT
         !$acc update self(scalar_old)

         scmin = scalar_old(1,1)
         scmax = scalar_old(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,scalar_old(k,iCell))
            scmax = max(scmax,scalar_old(k,iCell))
         end do
         end do
         call mpas_log_write(' scmin, scmin old in $r $r', realArgs=(/scmin,scmax/))

         !$acc update self(scalar_new)

         scmin = scalar_new(1,1)
         scmax = scalar_new(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,scalar_new(k,iCell))
            scmax = max(scmax,scalar_new(k,iCell))
         end do
         end do
         call mpas_log_write(' scmin, scmin new in ', realArgs=(/scmin,scmax/))
#endif

         !$acc parallel

         !
         !  vertical flux divergence, and min and max bounds for flux limiter
         !
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            ! zero flux at top and bottom
            wdtn(1,iCell) = 0.0_RKIND
            wdtn(nVertLevels+1,iCell) = 0.0_RKIND

            k = 1
            s_max(k,iCell) = max(scalar_old(1,iCell),scalar_old(2,iCell))
            s_min(k,iCell) = min(scalar_old(1,iCell),scalar_old(2,iCell))

            k = 2
            wdtn(k,iCell) = 0.0_RKIND
            s_max(k,iCell) = max(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
            s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
             
            !$acc loop vector
            do k=3,nVertLevels-1
               wdtn(k,iCell) = 0.0_RKIND
               s_max(k,iCell) = max(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
               s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
            end do
 
            k = nVertLevels
            wdtn(k,iCell) = 0.0_RKIND
            s_max(k,iCell) = max(scalar_old(k,iCell),scalar_old(k-1,iCell))
            s_min(k,iCell) = min(scalar_old(k,iCell),scalar_old(k-1,iCell))

            !
            ! pull s_min and s_max from the (horizontal) surrounding cells
            !

            ! speclal treatment of calculations involving hexagonal cells
            ! original code retained in select "default" case
            select case(nEdgesOnCell(iCell))
            case(6)
               !$acc loop vector
               do k=1, nVertLevels
                  s_max(k,iCell) = max(s_max(k,iCell), &
                       scalar_old(k, cellsOnCell(1,iCell)), &
                       scalar_old(k, cellsOnCell(2,iCell)), &
                       scalar_old(k, cellsOnCell(3,iCell)), &
                       scalar_old(k, cellsOnCell(4,iCell)), &
                       scalar_old(k, cellsOnCell(5,iCell)), &
                       scalar_old(k, cellsOnCell(6,iCell)))
                  s_min(k,iCell) = min(s_min(k,iCell), &
                       scalar_old(k, cellsOnCell(1,iCell)), &
                       scalar_old(k, cellsOnCell(2,iCell)), &
                       scalar_old(k, cellsOnCell(3,iCell)), &
                       scalar_old(k, cellsOnCell(4,iCell)), &
                       scalar_old(k, cellsOnCell(5,iCell)), &
                       scalar_old(k, cellsOnCell(6,iCell)))
               end do

            case default
               !$acc loop seq
               do i=1, nEdgesOnCell(iCell)

                  !$acc loop vector
                  do k=1, nVertLevels
                     s_max(k,iCell) = max(s_max(k,iCell),scalar_old(k, cellsOnCell(i,iCell)))
                     s_min(k,iCell) = min(s_min(k,iCell),scalar_old(k, cellsOnCell(i,iCell)))
                  end do
               end do
            end select

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel
         !
         !  horizontal flux divergence
         !
         !$acc loop gang worker private(ica, swa)
         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells
  
               ! special treatment of calculations involving edges between hexagonal cells
               ! original code retained in select "default" case
               ! be sure to see additional declarations near top of subroutine
               select case(nAdvCellsForEdge(iEdge))
               case(10)
                  !$acc loop vector
                  do jj=1,10
                     ica(jj)    = advCellsForEdge(jj,iEdge)
                     swa(jj,1)  = adv_coefs(jj,iEdge) + adv_coefs_3rd(jj,iEdge)
                     swa(jj,2)  = adv_coefs(jj,iEdge) - adv_coefs_3rd(jj,iEdge)
                  end do

                  !$acc loop vector
                  do k=1,nVertLevels
                     ii = merge(1, 2, uhAvg(k,iEdge) > 0)
                     flux_arr(k,iEdge) = uhAvg(k,iEdge)*( &
                          swa(1,ii)*scalar_new(k,ica(1)) + swa(2,ii)*scalar_new(k,ica(2)) + &
                          swa(3,ii)*scalar_new(k,ica(3)) + swa(4,ii)*scalar_new(k,ica(4)) + &
                          swa(5,ii)*scalar_new(k,ica(5)) + swa(6,ii)*scalar_new(k,ica(6)) + &
                          swa(7,ii)*scalar_new(k,ica(7)) + swa(8,ii)*scalar_new(k,ica(8)) + &
                          swa(9,ii)*scalar_new(k,ica(9)) + swa(10,ii)*scalar_new(k,ica(10)))
                  end do

               case default
                  !$acc loop vector
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  end do

                  !$acc loop seq
                  do i=1,nAdvCellsForEdge(iEdge)
                     iCell = advCellsForEdge(i,iEdge)

                     !$acc loop vector
                     do k=1,nVertLevels
                        scalar_weight = uhAvg(k,iEdge)*(adv_coefs(i,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(i,iEdge))
                        flux_arr(k,iEdge) = flux_arr(k,iEdge) + scalar_weight* scalar_new(k,iCell)
                     end do
                  end do
               end select

            else

               !$acc loop vector
               do k=1,nVertLevels
                  flux_arr(k,iEdge) = 0.0_RKIND
               end do

            end if

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel

         !
         !  vertical flux divergence for upwind update, we will put upwind update into scalar_new, and put factor of dt in fluxes
         !

         !$acc loop gang worker private(flux_upwind_arr)
         do iCell=cellSolveStart,cellSolveEnd

            k = 1
            scalar_new(k,iCell) = scalar_old(k,iCell) * rho_zz_old(k,iCell)

            !$acc loop vector
            do k = 2, nVertLevels
               scalar_new(k,iCell) = scalar_old(k,iCell)*rho_zz_old(k,iCell)
               flux_upwind_arr(k) = 0.0_RKIND
            end do

            !$acc loop vector
            do k = 1, nVertLevels-1
               scalar_new(k,iCell) = scalar_new(k,iCell) - flux_upwind_arr(k+1)*rdnw(k)
            end do

            !$acc loop vector
            do k = 2, nVertLevels
               scalar_new(k  ,iCell) = scalar_new(k  ,iCell) + flux_upwind_arr(k)*rdnw(k)
               wdtn(k,iCell) = dt*wdtn(k,iCell) - flux_upwind_arr(k)
            end do

            !
            ! scale_arr(SCALE_IN,:,:) and scale_arr(SCALE_OUT:,:) are used here to store the incoming and outgoing perturbation flux 
            ! contributions to the update:  first the vertical flux component, then the horizontal
            !

            !$acc loop vector
            do k=1,nVertLevels
               scale_arr(k,SCALE_IN, iCell) = - rdnw(k)*(min(0.0_RKIND,wdtn(k+1,iCell))-max(0.0_RKIND,wdtn(k,iCell)))
               scale_arr(k,SCALE_OUT,iCell) = - rdnw(k)*(max(0.0_RKIND,wdtn(k+1,iCell))-min(0.0_RKIND,wdtn(k,iCell)))
            end do

         end do

         !
         !  horizontal flux divergence for upwind update
         !

         !  upwind flux computation
         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            !$acc loop vector
            do k=1,nVertLevels
               flux_upwind_tmp(k,iEdge) = dvEdge(iEdge) * dt *   &
                      (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell2))
               flux_tmp(k,iEdge) = dt * flux_arr(k,iEdge) - flux_upwind_tmp(k,iEdge)
            end do

            if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
               !$acc loop vector
               do k=1,nVertLevels
                  flux_tmp(k,iEdge) = 0.0_RKIND
                  flux_arr(k,iEdge) = flux_upwind_tmp(k,iEdge)
               end do
            end if

         end do

         !$acc end parallel

!$OMP BARRIER

         !$acc parallel

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               !$acc loop vector
               do k=1, nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCell_sign(i,iCell) * flux_upwind_tmp(k,iEdge) * invAreaCell(iCell)
 
                  scale_arr(k,SCALE_OUT,iCell) = scale_arr(k,SCALE_OUT,iCell) &
                                                 - max(0.0_RKIND,edgesOnCell_sign(i,iCell)*flux_tmp(k,iEdge)) * invAreaCell(iCell)
                  scale_arr(k,SCALE_IN, iCell) = scale_arr(k,SCALE_IN, iCell) &
                                                 - min(0.0_RKIND,edgesOnCell_sign(i,iCell)*flux_tmp(k,iEdge)) * invAreaCell(iCell)
               end do

            end do
         end do


         !
         !  next, the limiter
         !

         ! simplification of limiter calculations
         ! worked through algebra and found equivalent form
         ! added benefit that it should address ifort single prec overflow issue
      if (local_advance_density) then
          !$acc loop gang worker
          do iCell=cellSolveStart,cellSolveEnd

             !$acc loop vector
             do k = 1, nVertLevels
               scale_factor = (s_max(k,iCell)*rho_zz_int(k,iCell) - scalar_new(k,iCell)) / &
                    (scale_arr(k,SCALE_IN,iCell)  + eps)
               scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )

               scale_factor = (s_min(k,iCell)*rho_zz_int(k,iCell) - scalar_new(k,iCell)) / &
                    (scale_arr(k,SCALE_OUT,iCell) - eps)
               scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
             end do
          end do
      else
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop vector
            do k = 1, nVertLevels
               scale_factor = (s_max(k,iCell)*rho_zz_new(k,iCell) - scalar_new(k,iCell)) / &
                    (scale_arr(k,SCALE_IN,iCell)  + eps)
               scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )

               scale_factor = (s_min(k,iCell)*rho_zz_new(k,iCell) - scalar_new(k,iCell)) / &
                    (scale_arr(k,SCALE_OUT,iCell) - eps)
               scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
            end do
         end do
      end if

         !$acc end parallel

         !
         !  communicate scale factors here.
         !  communicate only first halo row in these next two exchanges
         !

         MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
         !$acc update self(scale_arr)
         MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

!$OMP BARRIER
!$OMP MASTER
         call exchange_halo_group(block % domain, 'dynamics:scale')
!$OMP END MASTER
!$OMP BARRIER

         MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
         !$acc update device(scale_arr)
         MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

         !$acc parallel

         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells

               !$acc loop vector
               do k=1, nVertLevels
                  flux_upwind = dvEdge(iEdge) * dt *   &
                         (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell2))
                  flux_arr(k,iEdge) = dt*flux_arr(k,iEdge) - flux_upwind
               end do

               if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
                  !$acc loop vector
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  end do
               end if

            end if
         end do

         !
         !  rescale the fluxes
         !

         ! moved assignment to scalar_new from separate loop (see commented code below)
         ! into the following loops. Avoids having to save elements of flux array
         !$acc loop gang worker
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then

               !$acc loop vector
               do k = 1, nVertLevels
                  flux = flux_arr(k,iEdge)
                  flux = max(0.0_RKIND,flux) * min(scale_arr(k,SCALE_OUT,cell1), scale_arr(k,SCALE_IN, cell2)) &
                       + min(0.0_RKIND,flux) * min(scale_arr(k,SCALE_IN, cell1), scale_arr(k,SCALE_OUT,cell2))
                  flux_arr(k,iEdge) = flux
               end do
            end if
         end do
 
         !$acc end parallel

        !
        ! rescale the vertical flux
        !

!$OMP BARRIER
 
         !$acc parallel

         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd
 
            !$acc loop vector
            do k = 2, nVertLevels
               flux = wdtn(k,iCell)
               flux = max(0.0_RKIND,flux) * min(scale_arr(k-1,SCALE_OUT,iCell), scale_arr(k  ,SCALE_IN,iCell)) &
                    + min(0.0_RKIND,flux) * min(scale_arr(k  ,SCALE_OUT,iCell), scale_arr(k-1,SCALE_IN,iCell))
               wdtn(k,iCell) = flux
            end do
         end do

         !
         !  do the scalar update now that we have the fluxes
         !
         !$acc loop gang worker
         do iCell=cellSolveStart,cellSolveEnd

            !$acc loop seq
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCell_sign(i,iCell)*flux_arr(k,iEdge) * invAreaCell(iCell)
               end do
            end do

            if (local_advance_density) then
               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = (scalar_new(k,iCell) + (-rdnw(k)*(wdtn(k+1,iCell)-wdtn(k,iCell)) ) )/rho_zz_int(k,iCell)
               end do
            else
               !$acc loop vector
               do k=1,nVertLevels
                  scalar_new(k,iCell) = (scalar_new(k,iCell) + (-rdnw(k)*(wdtn(k+1,iCell)-wdtn(k,iCell)) ) )/rho_zz_new(k,iCell)
               end do
            end if
         end do

         !$acc end parallel

#ifdef DEBUG_TRANSPORT
         !$acc update self(scalar_new)
         !$acc update self(s_max)
         !$acc update self(s_min)
 
         scmin = scalar_new(1,1)
         scmax = scalar_new(1,1)
         do iCell = 1, nCellsSolve
         do k=1, nVertLevels
            scmax = max(scmax,scalar_new(k,iCell))
            scmin = min(scmin,scalar_new(k,iCell))
            if (s_max(k,iCell) < scalar_new(k,iCell)) then
               call mpas_log_write(' over - k,iCell,s_min,s_max,scalar_new ', intArgs=(/k,iCell/), realArgs=(/s_min(k,iCell),s_max(k,iCell),scalar_new(k,iCell)/))
            end if
            if (s_min(k,iCell) > scalar_new(k,iCell)) then
               call mpas_log_write(' under - k,iCell,s_min,s_max,scalar_new ', intArgs=(/k,iCell/), realArgs=(/s_min(k,iCell),s_max(k,iCell),scalar_new(k,iCell)/))
            end if
         end do
         end do
         call mpas_log_write(' scmin, scmax new out $r $r', realArgs=(/scmin,scmax/))
         call mpas_log_write(' icell_min, k_min ', intArgs=(/icellmax, kmax/))
#endif

         ! the update should be positive definite. but roundoff can sometimes leave small negative values
         ! hence the enforcement of PD in the copy back to the model state.
!$OMP BARRIER

         !$acc parallel

         !$acc loop gang worker
         do iCell=cellStart,cellEnd
            if(bdyMaskCell(iCell) <= nSpecZone) then ! regional_MPAS does spec zone update after transport.
               !$acc loop vector
               do k=1,nVertLevels
                  scalars_new(iScalar,k,iCell) = max(0.0_RKIND,scalar_new(k,iCell))
               end do
            end if
         end do

         !$acc end parallel

      end do !  loop over scalars

      MPAS_ACC_TIMER_START('atm_advance_scalars_mono [ACC_data_xfer]')
      if (local_advance_density) then
         !$acc exit data copyout(rho_zz_int)
      else
         !$acc exit data delete(rho_zz_new)
      end if
      !$acc exit data copyout(scalars_new)
      !$acc exit data delete(scalars_old, scale_arr, rho_zz_old, &
      !$acc                  uhAvg, rdnw)

      !$acc end data
      MPAS_ACC_TIMER_STOP('atm_advance_scalars_mono [ACC_data_xfer]')

   end subroutine atm_advance_scalars_mono_work_coldpool

end module mpas_atm_buoyx_transport
