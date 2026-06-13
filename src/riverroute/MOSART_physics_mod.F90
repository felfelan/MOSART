!-----------------------------------------------------------------------
!
MODULE MOSART_physics_mod
! Description: core code of MOSART. Can be incoporated within any land model via a interface module
! 
! Developed by Hongyi Li, 12/29/2011. 
! REVISION HISTORY:
! Jan 2012, only consider land surface water routing, no parallel computation
! May 2012, modified to be coupled with CLM
!-----------------------------------------------------------------------

! !USES:
  use shr_kind_mod  , only : r8 => shr_kind_r8
  use shr_sys_mod   , only : shr_sys_flush
  use shr_const_mod , only : SHR_CONST_REARTH, SHR_CONST_PI
  use shr_sys_mod   , only : shr_sys_abort
  use RtmVar        , only : iulog, barrier_timers, rtmlon, rtmlat, no3numeric_option
  use RunoffMod     , only : Tctl, TUnit, TRunoff, TPara, rtmCTL, &
                             SMatP_dnstrmno3, avsrc_dnstrmno3, avdst_dnstrmno3, &
                             SMatP_eroutUp, avsrc_eroutUp, avdst_eroutUp, &
                             SMatP_eroutno3Up, avsrc_eroutno3Up, avdst_eroutno3Up, &
                             SMatP_no3rUp, avsrc_no3rUp, avdst_no3rUp, &
                             SMatP_eroutAreaUp, avsrc_eroutAreaUp, avdst_eroutAreaUp, &
                             SMatP_ExUp, avsrc_ExUp, avdst_ExUp
  use RtmSpmd       , only : masterproc, mpicom_rof, iam, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, MPI_INTEGER
  use rof_cpl_indices, only : nt_rtm, rtm_tracers
  use perf_mod, only: t_startf, t_stopf
  use mct_mod
  use RtmTimeManager  , only : timemgr_init, get_nstep, get_curr_date
  use shr_infnan_mod  , only : isnan => shr_infnan_isnan

  implicit none
  private

  real(r8), parameter :: TINYVALUE = 1.0e-14_r8  ! double precision variable has a significance of about 16 decimal digits
  integer :: nt               ! loop indices
  integer :: ier 
  real(r8), parameter :: SLOPE1def = 0.1_r8        ! here give it a small value in order to avoid the abrupt change of hydraulic radidus etc.
  real(r8) :: sinatanSLOPE1defr   ! 1.0/sin(atan(slope1))
  public Euler
  public updatestate_hillslope
  public updatestate_subnetwork
  public updatestate_mainchannel
  public hillsloperouting
  public subnetworkrouting
  public mainchannelrouting

!-----------------------------------------------------------------------
                   
! !PUBLIC MEMBER FUNCTIONS:
  contains

!-----------------------------------------------------------------------
  subroutine Euler(ns)
  ! !DESCRIPTION: solve the ODEs with Euler algorithm
    implicit none    


    integer, intent(in) :: ns   
    integer  :: iunit, iunit2, m, k, kk, unitUp, cnt, ier, gindexUp, numbers(4)   !local index
	integer  :: year, mon, day, ymd, tod, numDT_rMAX, maxvalQloc     ! time information
    real(r8) :: localDeltaT, theDeltaT
    real(r8) :: negchan, negchanno3, temp_flow(8)
    real(r8), pointer :: temp_erout(:) , temp_eroutno3(:)
	
    real(r8), pointer :: no3r_global(:) , eroutno3_global(:), Ex_global(:)
    real(r8), pointer :: wr_global(:) , erout_global(:), mr_global(:)
    integer, pointer  :: gindex_global(:), gindex_task(:)
	
    real(r8), pointer :: no3r_task(:), eroutno3_task(:), Ex_task(:)
    real(r8), pointer :: wr_task(:), erout_task(:), mr_task(:)

    !------------------
    ! hillslope
    !------------------

    call get_curr_date(year, mon, day, tod)
    ymd = year*10000 + mon*100 + day

    call t_startf('mosartr_hillslope')
    do nt=1,nt_rtm
    if (TUnit%euler_calc(nt)) then
    do iunit=rtmCTL%begr,rtmCTL%endr
       if(TUnit%mask(iunit) > 0) then
          call hillslopeRouting(iunit,nt,Tctl%DeltaT)
          TRunoff%wh(iunit,nt) = TRunoff%wh(iunit,nt) + TRunoff%dwh(iunit,nt) * Tctl%DeltaT
          call UpdateState_hillslope(iunit,nt) ! No need to update for NO3!
          TRunoff%etin(iunit,nt) = (-TRunoff%ehout(iunit,nt) + TRunoff%qsub(iunit,nt)) * TUnit%area(iunit) * TUnit%frac(iunit)
          if (nt==1) then
              TRunoff%no3h(iunit) = TRunoff%no3h(iunit) + TRunoff%dno3h(iunit) * Tctl%DeltaT
			  TRunoff%etinno3(iunit) = (-TRunoff%ehoutno3(iunit) + TRunoff%no3_leached(iunit)) * TUnit%area(iunit) * TUnit%frac(iunit)
		  end if
       endif
    end do
    endif
    end do
    call t_stopf('mosartr_hillslope')

    ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'TRunoff%yh: ', & 
                                     ! minval(TRunoff%yh(rtmCTL%begr:rtmCTL%endr, 1)), &
                                     ! maxval(TRunoff%yh(rtmCTL%begr:rtmCTL%endr, 1))
    ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'no3_runoff: ', & 
                                     ! minval(TRunoff%no3_runoff(rtmCTL%begr:rtmCTL%endr)), &
                                     ! maxval(TRunoff%no3_runoff(rtmCTL%begr:rtmCTL%endr))
    ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'ehoutno3: ', & 
                                     ! minval(TRunoff%ehoutno3(rtmCTL%begr:rtmCTL%endr)), &
                                     ! maxval(TRunoff%ehoutno3(rtmCTL%begr:rtmCTL%endr))
    ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'no3h: ', & 
                                     ! minval(TRunoff%no3h(rtmCTL%begr:rtmCTL%endr)), &
                                     ! maxval(TRunoff%no3h(rtmCTL%begr:rtmCTL%endr))

    TRunoff%flow        = 0._r8
    TRunoff%erout_prev  = 0._r8
    TRunoff%eroutup_avg = 0._r8
    TRunoff%erlat_avg   = 0._r8
    negchan             = 9999.0_r8

    TRunoff%flowno3        = 0._r8
    TRunoff%eroutno3_prev  = 0._r8
    TRunoff%eroutno3up_avg = 0._r8
    TRunoff%erlatno3_avg   = 0._r8
    negchanno3             = 9999.0_r8

    TRunoff%no3rup_avg = 0._r8

    allocate(temp_erout(rtmCTL%begr:rtmCTL%endr))
    allocate(temp_eroutno3(rtmCTL%begr:rtmCTL%endr))

    allocate(no3r_global(rtmlon*rtmlat))
    allocate(eroutno3_global(rtmlon*rtmlat))
    allocate(wr_global(rtmlon*rtmlat))
    allocate(erout_global(rtmlon*rtmlat))
    allocate(Ex_global(rtmlon*rtmlat))
    allocate(mr_global(rtmlon*rtmlat))
    allocate(gindex_global(rtmlon*rtmlat))
	
    allocate(no3r_task(rtmlon*rtmlat))
    allocate(eroutno3_task(rtmlon*rtmlat))
    allocate(wr_task(rtmlon*rtmlat))
    allocate(erout_task(rtmlon*rtmlat))
    allocate(Ex_task(rtmlon*rtmlat))
    allocate(mr_task(rtmlon*rtmlat))
    allocate(gindex_task(rtmlon*rtmlat))
	
    do m=1,Tctl%DLevelH2R

       !--- accumulate/average erout at prior timestep (used in eroutUp calc) for budget analysis
       do nt=1,nt_rtm
       if (TUnit%euler_calc(nt)) then
       do iunit=rtmCTL%begr,rtmCTL%endr
          TRunoff%erout_prev(iunit,nt) = TRunoff%erout_prev(iunit,nt) + TRunoff%erout(iunit,nt)
		  if (nt==1) TRunoff%eroutno3_prev(iunit) = TRunoff%eroutno3_prev(iunit) + TRunoff%eroutno3(iunit)
       end do
       end if
       end do
       ! write(*,*) 'I am here I'
       !------------------
       ! subnetwork
       !------------------

       call t_startf('mosartr_subnetwork')    
       TRunoff%erlateral(:,:) = 0._r8
       TRunoff%erlateralno3(:) = 0._r8
       do nt=1,nt_rtm
       if (TUnit%euler_calc(nt)) then
       do iunit=rtmCTL%begr,rtmCTL%endr
          if(TUnit%mask(iunit) > 0) then
             localDeltaT = Tctl%DeltaT/Tctl%DLevelH2R/TUnit%numDT_t(iunit)
             do k=1,TUnit%numDT_t(iunit)
                call subnetworkRouting(iunit,nt,localDeltaT)
                TRunoff%wt(iunit,nt) = TRunoff%wt(iunit,nt) + TRunoff%dwt(iunit,nt) * localDeltaT				
                call UpdateState_subnetwork(iunit,nt) ! No need to update for NO3!
                if (nt==1) then
                   TRunoff%no3t(iunit) = TRunoff%no3t(iunit) + TRunoff%dno3t(iunit) * localDeltaT
                   TRunoff%erlateralno3(iunit) = TRunoff%erlateralno3(iunit)-TRunoff%etoutno3(iunit)
                end if					
                TRunoff%erlateral(iunit,nt) = TRunoff%erlateral(iunit,nt)-TRunoff%etout(iunit,nt)
             end do ! numDT_t
             if (nt==1) then
                TRunoff%erlateralno3(iunit) = TRunoff%erlateralno3(iunit) / TUnit%numDT_t(iunit)
             end if
             TRunoff%erlateral(iunit,nt) = TRunoff%erlateral(iunit,nt) / TUnit%numDT_t(iunit)
          endif
       end do ! iunit
       endif  ! euler_calc
       end do ! nt
       call t_stopf('mosartr_subnetwork')    


       ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'etoutno3: ', & 
                                     ! minval(TRunoff%etoutno3(rtmCTL%begr:rtmCTL%endr)), &
                                     ! maxval(TRunoff%etoutno3(rtmCTL%begr:rtmCTL%endr))
       ! if (masterproc) write(iulog,'(a25,f20.2, f20.2)'), 'etinno3: ', & 
                                     ! minval(TRunoff%etinno3(rtmCTL%begr:rtmCTL%endr)), &
                                     ! maxval(TRunoff%etinno3(rtmCTL%begr:rtmCTL%endr))
       ! write(*,*) 'I am here II'
       !------------------
       ! upstream interactions
       !------------------

       if (barrier_timers) then
          call t_startf('mosartr_SMeroutUp_barrier')    
          call mpi_barrier(mpicom_rof,ier)
          call t_stopf('mosartr_SMeroutUp_barrier')    
       endif

       call t_startf('mosartr_SMeroutUp')    
       TRunoff%eroutUp = 0._r8
       TRunoff%eroutno3Up = 0._r8
       TRunoff%no3rUp = 0._r8
       TRunoff%eroutAreaUp = 0._r8
       TRunoff%ExUp = 0._r8
#ifdef NO_MCT
       do iunit=rtmCTL%begr,rtmCTL%endr
       do k=1,TUnit%nUp(iunit)
          unitUp = Tunit%iUp(iunit,k)
          do nt=1,nt_rtm
             TRunoff%eroutUp(iunit,nt) = TRunoff%eroutUp(iunit,nt) + TRunoff%erout(unitUp,nt)
             if (nt==1) TRunoff%eroutno3Up(iunit) = TRunoff%eroutno3Up(iunit) + TRunoff%eroutno3(unitUp) 
          end do
       end do
       end do
#else

       !--- copy erout into avsrc_eroutUp ---
       call mct_avect_zero(avsrc_eroutUp)
       call mct_avect_zero(avsrc_eroutno3Up)	   
       call mct_avect_zero(avsrc_no3rUp)
       call mct_avect_zero(avsrc_eroutAreaUp)
       call mct_avect_zero(avsrc_ExUp)

       cnt = 0
       do iunit = rtmCTL%begr,rtmCTL%endr
          cnt = cnt + 1
          do nt = 1,nt_rtm
             avsrc_eroutUp%rAttr(nt,cnt) = TRunoff%erout(iunit,nt)
			 if (nt==1) then 
                 avsrc_eroutno3Up%rAttr(nt,cnt) = TRunoff%eroutno3(iunit)
			     avsrc_no3rUp%rAttr(nt,cnt) = TRunoff%no3r(iunit) * TRunoff%erout(iunit,nt)
                 avsrc_eroutAreaUp%rAttr(nt,cnt) = TRunoff%mr(iunit,nt) * TRunoff%erout(iunit,nt)
                 avsrc_ExUp%rAttr(nt,cnt) = LongiDisper(TRunoff%vr(iunit,nt), &
                                            TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                            TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt)) * TRunoff%erout(iunit,nt)
             end if
          enddo
       enddo
       call mct_avect_zero(avdst_eroutUp)
       call mct_avect_zero(avdst_eroutno3Up)
       call mct_avect_zero(avdst_no3rUp)
       call mct_avect_zero(avdst_eroutAreaUp)
       call mct_avect_zero(avdst_ExUp)

       call mct_sMat_avMult(avsrc_eroutUp, sMatP_eroutUp, avdst_eroutUp)
       call mct_sMat_avMult(avsrc_eroutno3Up, sMatP_eroutno3Up, avdst_eroutno3Up)
       call mct_sMat_avMult(avsrc_no3rUp, sMatP_no3rUp, avdst_no3rUp)
       call mct_sMat_avMult(avsrc_eroutAreaUp, sMatP_eroutAreaUp, avdst_eroutAreaUp)
       call mct_sMat_avMult(avsrc_ExUp, sMatP_ExUp, avdst_ExUp)

       !--- add mapped eroutUp to TRunoff ---
       cnt = 0
       do iunit = rtmCTL%begr,rtmCTL%endr
          cnt = cnt + 1
          do nt = 1,nt_rtm
             TRunoff%eroutUp(iunit,nt) = avdst_eroutUp%rAttr(nt,cnt)
             if (nt==1) then 
                TRunoff%eroutno3Up(iunit) = avdst_eroutno3Up%rAttr(nt,cnt)
                if (TRunoff%eroutUp(iunit,nt) /= 0._r8) then
                   TRunoff%no3rUp(iunit) = avdst_no3rUp%rAttr(nt,cnt)/ TRunoff%eroutUp(iunit,nt)
                   TRunoff%eroutAreaUp(iunit) = avdst_eroutAreaUp%rAttr(nt,cnt)/ TRunoff%eroutUp(iunit,nt)
                   TRunoff%ExUp(iunit) = avdst_ExUp%rAttr(nt,cnt)/ TRunoff%eroutUp(iunit,nt)
                else
                   TRunoff%no3rUp(iunit) = avdst_no3rUp%rAttr(nt,cnt)
                   TRunoff%eroutAreaUp(iunit) = avdst_eroutAreaUp%rAttr(nt,cnt)
                   TRunoff%ExUp(iunit) = avdst_ExUp%rAttr(nt,cnt)
                endif
             endif			 
          enddo
       enddo
#endif
       call t_stopf('mosartr_SMeroutUp')    

       TRunoff%eroutup_avg = TRunoff%eroutup_avg + TRunoff%eroutUp
       TRunoff%erlat_avg   = TRunoff%erlat_avg   + TRunoff%erlateral

       TRunoff%eroutno3up_avg = TRunoff%eroutno3up_avg + TRunoff%eroutno3Up
       TRunoff%erlatno3_avg   = TRunoff%erlatno3_avg   + TRunoff%erlateralno3

       TRunoff%no3rup_avg = TRunoff%no3rup_avg + TRunoff%no3rUp

       !------------------
       ! downstream interactions (this didn't work!)
       !------------------

       ! if (barrier_timers) then
          ! call t_startf('mosartr_SMdnstrm_barrier')
          ! call mpi_barrier(mpicom_rof,ier)
          ! call t_stopf ('mosartr_SMdnstrm_barrier')
       ! endif

       ! call t_startf('mosartr_SMdnstrm')
       ! TRunoff%eroutno3Dn(:) = 0._r8
       !!--- copy fluxout into avsrc_dnstrm ---
       ! call mct_avect_zero(avsrc_dnstrmno3)
       ! cnt = 0
       ! do iunit = rtmCTL%begr,rtmCTL%endr
          ! cnt = cnt + 1
          ! nt = 1
          ! avsrc_dnstrmno3%rAttr(nt,cnt) = TRunoff%eroutno3(iunit)

       ! enddo
       ! call mct_avect_zero(avdst_dnstrmno3)

       ! call mct_sMat_avMult(avsrc_dnstrmno3, sMatP_dnstrmno3, avdst_dnstrmno3)

       !!--- add mapped fluxout to sfluxin ---
       ! cnt = 0

       ! do iunit = rtmCTL%begr,rtmCTL%endr
          ! cnt = cnt + 1
          ! nt = 1
          ! TRunoff%eroutno3Dn(iunit) = avdst_dnstrmno3%rAttr(nt,cnt)
       ! enddo
       ! call t_stopf('mosartr_SMdnstrm')


       ! no3r_global(:)     = 0._r8
       ! 
       ! wr_global(:)       = 0._r8

       ! no3r_task(:)     = 0._r8
       ! 
       ! wr_task(:)       = 0._r8

       ! do iunit = rtmCTL%begr,rtmCTL%endr
          ! no3r_task(rtmCTL%gindex(iunit)) = TRunoff%no3r(iunit)
          ! eroutno3_task(rtmCTL%gindex(iunit)) = TRunoff%eroutno3(iunit)
          ! wr_task(rtmCTL%gindex(iunit)) = TRunoff%wr(iunit,1)


       ! enddo

       ! call mpi_allreduce(no3r_task, no3r_global, rtmlon*rtmlat, &
                          ! MPI_REAL8, MPI_SUM, mpicom_rof, ier) 
       ! call mpi_allreduce(eroutno3_task, eroutno3_global, rtmlon*rtmlat, &
                          ! MPI_REAL8, MPI_SUM, mpicom_rof, ier) 
       ! call mpi_allreduce(wr_task, wr_global, rtmlon*rtmlat, &
                          ! MPI_REAL8, MPI_SUM, mpicom_rof, ier) 

       ! numbers = (/7022, 7023, 7024, 7025, 7026, 7027, 7028, 7183, 7189/)
       ! numbers = (/2117, 2118, 6322, 6162/)
       ! numbers = (/12933,12934,12935,12936/)
       numbers = (/12933,12934,12935,13093/)
	   theDeltaT = Tctl%DeltaT/Tctl%DLevelH2R
       ! if (ymd>20000127) then
          ! do iunit = rtmCTL%begr,rtmCTL%endr
          ! if (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit))) then
             !! Test for no3
             ! write(iulog,'(a47,i8,i8,i8,i8,i10, i10, i10, i6)') 'iam, iunit, gindex, ID, dnID, ymd, tod+Dt, nUp:', &
                   ! iam,iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), ymd, &
                   ! tod+int(theDeltaT*(Tctl%DLevelH2R*(ns-1)+m)), TUnit%nUp(iunit)

             ! write(iulog,'(a47,i8,i8,ES15.5,ES15.5,ES15.5,ES15.5)')    'iam, iunit, outItslf, outUp, no3rItsld, no3rUp:', &
                   ! iam,iunit, TRunoff%eroutno3(iunit), TRunoff%eroutno3Up(iunit), TRunoff%no3r(iunit), TRunoff%no3rUp(iunit)!, TRunoff%eroutno3Dn(iunit)

             ! write(iulog,'(a47,i8,i8,ES15.5,ES15.5)')    'iam, iunit, globalout(iunit), globalout(Dn):   ', &
                   ! iam,iunit, eroutno3_global(rtmCTL%gindex(iunit)), eroutno3_global(rtmCTL%dsig(iunit))

             ! write(iulog,'(a47,i8,i8,ES15.5,ES15.5)')    'iam, iunit, globalno3r(iunit), globalno3r(Dn): ', &
                   ! iam,iunit, no3r_global(rtmCTL%gindex(iunit)), no3r_global(rtmCTL%dsig(iunit))

             !! Test for Q
             ! write(iulog,'(a40,i8,i8,i8,i8,i10, i10, i10)') 'iam, iunit, gindex, ID, dnID,ymd,tod+Dt:', &
             ! iam,iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), ymd, tod+int(theDeltaT*(Tctl%DLevelH2R*(ns-1)+m))
             ! write(iulog,'(a40,i8,i8,ES15.5,ES15.5)')    'iam, iunit, Itself, Up,   :           ', &
             ! iam,iunit, TRunoff%erout(iunit,1), TRunoff%eroutUp(iunit,1)
             ! write(iulog,'(a40,i8,i8,ES15.5,ES15.5)')    'iam, iunit, global(iunit), global(Dn):', &
             ! iam,iunit, erout_global(rtmCTL%gindex(iunit)), erout_global(rtmCTL%dsig(iunit))

             ! write(iulog,*) ' '
             ! call shr_sys_flush(iulog)
          ! endif
          ! enddo
       ! end if
       ! write(*,*) 'I am here III'

       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       ! erout_global(:)  = 0._r8
       ! no3r_global(:)   = 0._r8
       ! Ex_global(:)     = 0._r8
       ! mr_global(:)     = 0._r8
       ! wr_global(:)     = 0._r8
       ! eroutno3_global(:) = 0._r8
       ! gindex_global(:) = 0

       ! erout_task(:)   = 0._r8
       ! no3r_task(:)    = 0._r8
       ! Ex_task(:)     = 0._r8
       ! mr_task(:)     = 0._r8
       ! wr_task(:)       = 0._r8
       ! eroutno3_task(:) = 0._r8
       ! gindex_task(:) = 0
	   
       !!! if ((no3numeric_option .ne. 'sameasQ') .and. (nt==1)) then
       ! if (no3numeric_option .ne. 'sameasQ') then
           ! do iunit = rtmCTL%begr,rtmCTL%endr
              !!! gindex_task(rtmCTL%gindex(iunit)) = rtmCTL%gindex(iunit)
              ! gindex_task(iunit) = rtmCTL%gindex(iunit)
              ! no3r_task(rtmCTL%gindex(iunit)) = TRunoff%no3r(iunit)
              ! erout_task(rtmCTL%gindex(iunit)) = TRunoff%erout(iunit,1)
              ! eroutno3_task(rtmCTL%gindex(iunit)) = TRunoff%eroutno3(iunit)
              ! mr_task(rtmCTL%gindex(iunit)) = TRunoff%mr(iunit,1)
              ! wr_task(rtmCTL%gindex(iunit)) = TRunoff%wr(iunit,1)
              ! Ex_task(rtmCTL%gindex(iunit)) = LongiDisper(TRunoff%vr(iunit,1), &
                                            ! TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                            ! TRunoff%yr(iunit,1),TRunoff%rr(iunit,1))
           ! enddo

           ! call mpi_barrier(mpicom_rof,ier)
           ! call mpi_allreduce(gindex_task, gindex_global, rtmlon*rtmlat, &
                              ! MPI_INTEGER, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(no3r_task, no3r_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(erout_task, erout_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(Ex_task, Ex_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(mr_task, mr_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(wr_task, wr_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier)
           ! call mpi_allreduce(eroutno3_task, eroutno3_global, rtmlon*rtmlat, &
                              ! MPI_REAL8, MPI_SUM, mpicom_rof, ier) 
           ! call mpi_barrier(mpicom_rof,ier)

           ! do iunit=rtmCTL%begr,rtmCTL%endr
           ! if (TUnit%nUp(iunit)>0) then
              ! temp_flow(:) = 0._r8
              ! do k=1,TUnit%nUp(iunit)
                 ! unitUp = Tunit%iUp(iunit,k)
				 !!! write(*,*) 'unitUp, rtmCTL%gindex(unitUp)', unitUp, rtmCTL%gindex(unitUp)
				 !!! write(*,*) 'erout_global(rtmCTL%gindex(unitUp))', erout_global(rtmCTL%gindex(unitUp))
                 !!! temp_flow(k) = erout_global(rtmCTL%gindex(unitUp))
                 ! temp_flow(k) = wr_global(gindex_global(unitUp))				
              ! enddo
		      !!! finding the location (1-8) of max Q, then convert to id
			  ! maxvalQloc = maxloc(temp_flow,dim=1)
              ! TUnit%maxUp(iunit) = Tunit%iUp(iunit,maxvalQloc)
           ! end if 
           ! enddo
           ! do iunit = rtmCTL%begr,rtmCTL%endr
             !!! if (iunit==14628) then
             ! if (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit))) then

                ! write(iulog,'(a70)') '***********************'
                ! write(iulog,'(a70,i8,i8,i8,i10, i10, i10, i10, i6)') 'iunit, gindex, ID, dnID, ymd, tod-10800, tod-10800-720+Dt, nUp:', &
                   ! iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), ymd, tod-10800, &
                   ! tod-10800+int(theDeltaT*(Tctl%DLevelH2R*(ns-1)+m-1)), TUnit%nUp(iunit)
                ! write(iulog,'(a70,i8,i8,i8,i8,i8,i8,i8,i8,i8,i8)') 'iunit, maxUp, Neighbours IDs:', iunit,TUnit%maxUp(iunit),Tunit%iUp(iunit,:)
                ! if (TUnit%nUp(iunit)>0) then
                ! do k=1,TUnit%nUp(iunit)
                   ! unitUp = Tunit%iUp(iunit,k)
                   ! gindexUp = gindex_global(unitUp)
                   ! write(iulog,'(a70,i8,i10,i10,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit, unitUp, gindex, Neighbours wr, no3r, erout, eroutno3:', &
                   ! iunit, unitUp, gindexUp, wr_global(gindexUp), no3r_global(gindexUp), erout_global(gindexUp), eroutno3_global(gindexUp)
                ! enddo
                ! write(iulog,'(a70,i8,ES15.5,ES15.5)') 'iunit, Ex_global, Ex_globalUp:', &
                                                      ! iunit, Ex_global(rtmCTL%gindex(iunit)), Ex_global(gindex_global(TUnit%maxUp(iunit)))
                ! write(iulog,'(a70, i8, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit,  vr, nr, rwidth, yr, rr: ', &
                                                      ! iunit, TRunoff%vr(iunit,1), TUnit%nr(iunit), TUnit%rwidth(iunit), TRunoff%yr(iunit,1), TRunoff%rr(iunit,1)
                ! write(iulog,'(a70, i8, ES15.5, ES15.5)') 'iunit, rlen, wr: ', &
                                                      ! iunit, TUnit%rlen(iunit), TRunoff%wr(iunit,1)
                ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  eroutno3Up, eroutno3, globeroutno3(iunit), globeroutno3(Dn): ', &
                                                      ! iunit, TRunoff%eroutno3Up(iunit), TRunoff%eroutno3(iunit), eroutno3_global(rtmCTL%gindex(iunit)), eroutno3_global(rtmCTL%dsig(iunit))	
                ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  no3rUp, no3r, globalno3r(iunit), globalno3r(Dn): ', &
                                                      ! iunit, TRunoff%no3rUp(iunit), TRunoff%no3r(iunit), no3r_global(rtmCTL%gindex(iunit)), no3r_global(rtmCTL%dsig(iunit))								
                ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  eroutUp, erout, globalerout(iunit), globalerout(Dn): ', &
                                                      ! iunit, TRunoff%eroutUp(iunit,1), TRunoff%erout(iunit,1), erout_global(rtmCTL%gindex(iunit)), erout_global(rtmCTL%dsig(iunit))								
                ! write(iulog,'(a70)') '***********************'
                ! write(iulog,*) ''
                ! endif ! nUp(iunit)>0
             ! endif
           ! enddo
       ! end if ! 'sameasQ'
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

       !------------------
       ! channel routing
       !------------------

       call t_startf('mosartr_chanroute')
       call shr_mpi_max(maxval(Tunit%numDT_r),numDT_rMAX,mpicom_rof,'numDT_r',all=.false.)
       call mpi_bcast (numDT_rMAX    ,   1, MPI_INTEGER, 0, mpicom_rof, ier)

       localDeltaT = Tctl%DeltaT/Tctl%DLevelH2R/numDT_rMAX	   
       ! write(*,*) 'I am here III'
       do nt=1,nt_rtm
       if (TUnit%euler_calc(nt)) then
         temp_erout(:) = 0._r8
         if (nt==1) temp_eroutno3(:) = 0._r8
         do k=1,numDT_rMAX

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            erout_global(:)  = 0._r8
            no3r_global(:)   = 0._r8
            Ex_global(:)     = 0._r8
            mr_global(:)     = 0._r8
            wr_global(:)     = 0._r8
            eroutno3_global(:) = 0._r8
            gindex_global(:) = 0

            erout_task(:)   = 0._r8
            no3r_task(:)    = 0._r8
            Ex_task(:)     = 0._r8
            mr_task(:)     = 0._r8
            wr_task(:)       = 0._r8
            eroutno3_task(:) = 0._r8
            gindex_task(:) = 0
	   
            !!!! if ((no3numeric_option .ne. 'sameasQ') .and. (nt==1)) then
            if ((no3numeric_option .ne. 'sameasQ') .and. (nt==1)) then
                do iunit = rtmCTL%begr,rtmCTL%endr
                      !!!! gindex_task(rtmCTL%gindex(iunit)) = rtmCTL%gindex(iunit)
                      gindex_task(iunit) = rtmCTL%gindex(iunit)
                      no3r_task(rtmCTL%gindex(iunit)) = TRunoff%no3r(iunit)
                      erout_task(rtmCTL%gindex(iunit)) = TRunoff%erout(iunit,1)
                      eroutno3_task(rtmCTL%gindex(iunit)) = TRunoff%eroutno3(iunit)
                      mr_task(rtmCTL%gindex(iunit)) = TRunoff%mr(iunit,1)
                      wr_task(rtmCTL%gindex(iunit)) = TRunoff%wr(iunit,1)
                      Ex_task(rtmCTL%gindex(iunit)) = LongiDisper(TRunoff%vr(iunit,1), &
                                            TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                            TRunoff%yr(iunit,1),TRunoff%rr(iunit,1))
                enddo

                call mpi_barrier(mpicom_rof,ier)
                call mpi_allreduce(gindex_task, gindex_global, rtmlon*rtmlat, &
                              MPI_INTEGER, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(no3r_task, no3r_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(erout_task, erout_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(Ex_task, Ex_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(mr_task, mr_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(wr_task, wr_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier)
                call mpi_allreduce(eroutno3_task, eroutno3_global, rtmlon*rtmlat, &
                              MPI_REAL8, MPI_SUM, mpicom_rof, ier) 
                call mpi_barrier(mpicom_rof,ier)

                do iunit=rtmCTL%begr,rtmCTL%endr
                if (TUnit%nUp(iunit)>0) then
                   temp_flow(:) = 0._r8
                   do kk=1,TUnit%nUp(iunit)
                      unitUp = Tunit%iUp(iunit,kk)
                      !!!! write(*,*) 'unitUp, rtmCTL%gindex(unitUp)', unitUp, rtmCTL%gindex(unitUp)
                      !!!! write(*,*) 'erout_global(rtmCTL%gindex(unitUp))', erout_global(rtmCTL%gindex(unitUp))
                      !!!! temp_flow(kk) = erout_global(rtmCTL%gindex(unitUp))
                      temp_flow(kk) = wr_global(gindex_global(unitUp))				
                   enddo
                   !!!! finding the location (1-8) of max Q, then convert to id
                   maxvalQloc = maxloc(temp_flow,dim=1)
                   TUnit%maxUp(iunit) = Tunit%iUp(iunit,maxvalQloc)
                end if 
                enddo
                ! do iunit = rtmCTL%begr,rtmCTL%endr
                  !!!! if (iunit==14628) then
                  ! if (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit))) then

                     ! write(iulog,'(a70)') '***********************'
                     ! write(iulog,'(a70,i8,i8,i8,i10, i10, i10, i10, i6)') 'iunit, gindex, ID, dnID, ymd, tod-10800, tod-10800+Dt, nUp:', &
                        ! iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), ymd, tod-10800, &
                        ! tod-10800+int(localDeltaT*(numDT_rMAX*Tctl%DLevelH2R*(ns-1)+numDT_rMAX*(m-1)+k)), TUnit%nUp(iunit)

                     ! write(iulog,'(a70,i8,i8,i8,i8,i8,i8,i8,i8,i8,i8)') 'iunit, maxUp, Neighbours IDs:', iunit,TUnit%maxUp(iunit),Tunit%iUp(iunit,:)
                     ! if (TUnit%nUp(iunit)>0) then
                     ! do kk=1,TUnit%nUp(iunit)
                        ! unitUp = Tunit%iUp(iunit,kk)
                        ! gindexUp = gindex_global(unitUp)
                        ! write(iulog,'(a70,i8,i10,i10,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit, unitUp, gindex, Neighbours wr, no3r, erout, eroutno3:', &
                        ! iunit, unitUp, gindexUp, wr_global(gindexUp), no3r_global(gindexUp), erout_global(gindexUp), eroutno3_global(gindexUp)
                     ! enddo
                     ! write(iulog,'(a70,i8,ES15.5,ES15.5)') 'iunit, Ex_global, Ex_globalUp:', &
                                                      ! iunit, Ex_global(rtmCTL%gindex(iunit)), Ex_global(gindex_global(TUnit%maxUp(iunit)))
                     ! write(iulog,'(a70, i8, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit,  vr, nr, rwidth, yr, rr: ', &
                                                      ! iunit, TRunoff%vr(iunit,1), TUnit%nr(iunit), TUnit%rwidth(iunit), TRunoff%yr(iunit,1), TRunoff%rr(iunit,1)
                     ! write(iulog,'(a70, i8, ES15.5, ES15.5)') 'iunit, rlen, wr: ', &
                                                      ! iunit, TUnit%rlen(iunit), TRunoff%wr(iunit,1)
                     ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  eroutno3Up, eroutno3, globeroutno3(iunit), globeroutno3(Dn): ', &
                                                      ! iunit, TRunoff%eroutno3Up(iunit), TRunoff%eroutno3(iunit), eroutno3_global(rtmCTL%gindex(iunit)), eroutno3_global(rtmCTL%dsig(iunit))	
                     ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  no3rUp, no3r, globalno3r(iunit), globalno3r(Dn): ', &
                                                      ! iunit, TRunoff%no3rUp(iunit), TRunoff%no3r(iunit), no3r_global(rtmCTL%gindex(iunit)), no3r_global(rtmCTL%dsig(iunit))								
                     ! write(iulog,'(a70,i8,ES15.5,ES15.5,ES15.5,ES15.5)') 'iunit,  eroutUp, erout, globalerout(iunit), globalerout(Dn): ', &
                                                      ! iunit, TRunoff%eroutUp(iunit,1), TRunoff%erout(iunit,1), erout_global(rtmCTL%gindex(iunit)), erout_global(rtmCTL%dsig(iunit))								
                     ! write(iulog,'(a70)') '***********************'
                     ! write(iulog,*) ''
                     ! endif ! nUp(iunit)>0
                  ! endif
                ! enddo
            end if ! 'sameasQ'

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            do iunit=rtmCTL%begr,rtmCTL%endr
            if(TUnit%mask(iunit) > 0) then

               call mainchannelRouting(iunit, nt, localDeltaT, gindex_global, no3r_global, erout_global, &
                                       eroutno3_global, mr_global, Ex_global, k, numDT_rMAX, m, Tctl%DLevelH2R, ns)
               TRunoff%wr(iunit,nt) = TRunoff%wr(iunit,nt) + TRunoff%dwr(iunit,nt) * localDeltaT
               if (nt==1) TRunoff%no3r(iunit) = TRunoff%no3r(iunit) + TRunoff%dno3r(iunit) * localDeltaT

               ! check for negative channel storage
               ! if(TRunoff%wr(iunit,1) < -1.e-10) then
                  ! write(iulog,*) 'Negative channel storage! ', iunit, TRunoff%wr(iunit,1)
                  ! call shr_sys_abort('mosart: negative channel storage')
               ! end if
               call UpdateState_mainchannel(iunit,nt) ! No need to update for NO3!

               ! erout here might be inflow to some downstream subbasin, so treat it differently than erlateral
               temp_erout(iunit) = temp_erout(iunit) + TRunoff%erout(iunit,nt) 
               if (nt==1) temp_eroutno3(iunit) = temp_eroutno3(iunit) + TRunoff%eroutno3(iunit)
            endif
            end do ! iunit
         end do !  k
         ! write(*,*) 'I am here IV'
         do iunit=rtmCTL%begr,rtmCTL%endr
            if(TUnit%mask(iunit) > 0) then
            temp_erout(iunit) = temp_erout(iunit) / numDT_rMAX
            TRunoff%erout(iunit,nt) = temp_erout(iunit)
            TRunoff%flow(iunit,nt) = TRunoff%flow(iunit,nt) - TRunoff%erout(iunit,nt)

               if (nt==1) then 
                  temp_eroutno3(iunit) = temp_eroutno3(iunit) / numDT_rMAX
                  TRunoff%eroutno3(iunit) = temp_eroutno3(iunit)
                  TRunoff%flowno3(iunit) = TRunoff%flowno3(iunit) - TRunoff%eroutno3(iunit)
               endif
            endif
         end do !iunit
         ! write(*,*) 'I am here V'
       endif  ! euler_calc

       end do ! nt
       negchan = min(negchan, minval(TRunoff%wr(:,:)))
       if (nt==1) negchanno3 = min(negchanno3, minval(TRunoff%no3r(:)))

       call t_stopf('mosartr_chanroute')    
    end do  !m
    ! write(*,*) 'I am here VI'
! check for negative channel storage
    if (negchan < -1.e-10 .or. negchanno3 < -1.e-10) then
       write(iulog,*) 'Warning: Negative channel storage/NO3 found! ',negchan
!       call shr_sys_abort('mosart: negative channel storage')
    endif
    TRunoff%flow = TRunoff%flow / Tctl%DLevelH2R
    TRunoff%erout_prev = TRunoff%erout_prev / Tctl%DLevelH2R
    TRunoff%eroutup_avg = TRunoff%eroutup_avg / Tctl%DLevelH2R
    TRunoff%erlat_avg = TRunoff%erlat_avg / Tctl%DLevelH2R

    TRunoff%flowno3 = TRunoff%flowno3 / Tctl%DLevelH2R
    TRunoff%eroutno3_prev = TRunoff%eroutno3_prev / Tctl%DLevelH2R
    TRunoff%eroutno3up_avg = TRunoff%eroutno3up_avg / Tctl%DLevelH2R
    TRunoff%erlatno3_avg = TRunoff%erlatno3_avg / Tctl%DLevelH2R

    TRunoff%no3rup_avg = TRunoff%no3rup_avg / Tctl%DLevelH2R

    deallocate(temp_erout)
    deallocate(temp_eroutno3)

    deallocate(no3r_global)
    deallocate(eroutno3_global)
    deallocate(wr_global)
    deallocate(erout_global)
    deallocate(Ex_global)
    deallocate(mr_global)
    deallocate(gindex_global)

    deallocate(no3r_task)
    deallocate(eroutno3_task)
    deallocate(wr_task)
    deallocate(erout_task)
    deallocate(Ex_task)
    deallocate(mr_task)
    deallocate(gindex_task)

  end subroutine Euler

!-----------------------------------------------------------------------

  subroutine hillslopeRouting(iunit, nt, theDeltaT)
  ! !DESCRIPTION: Hillslope routing considering uniform runoff generation across hillslope
    implicit none
    
    integer, intent(in) :: iunit, nt
    real(r8), intent(in) :: theDeltaT    

!  !TRunoff%ehout(iunit,nt) = -CREHT(TUnit%hslp(iunit), TUnit%nh(iunit), TUnit%Gxr(iunit), TRunoff%yh(iunit,nt))
    TRunoff%ehout(iunit,nt) = -CREHT_nosqrt(TUnit%hslpsqrt(iunit), TUnit%nh(iunit), TUnit%Gxr(iunit), TRunoff%yh(iunit,nt))

    if (nt==1) then 
        ! TRunoff%ehoutno3(iunit) = TRunoff%ehout(iunit,nt) * TRunoff%no3h(iunit) / TRunoff%yh(iunit,nt)
        TRunoff%ehoutno3(iunit) = TRunoff%ehout(iunit,nt) * TRunoff%no3h(iunit) * TUnit%Gxr(iunit)
        if(TRunoff%ehoutno3(iunit) < 0._r8 .and. &
           TRunoff%no3h(iunit) + (TRunoff%no3_runoff(iunit) + TRunoff%ehoutno3(iunit)) * theDeltaT < TINYVALUE) then
           TRunoff%ehoutno3(iunit) = -(TRunoff%no3_runoff(iunit) + TRunoff%no3h(iunit) / theDeltaT)  
        end if
    end if
 	
    if(TRunoff%ehout(iunit,nt) < 0._r8 .and. &
       TRunoff%wh(iunit,nt) + (TRunoff%qsur(iunit,nt) + TRunoff%ehout(iunit,nt)) * theDeltaT < TINYVALUE) then
       TRunoff%ehout(iunit,nt) = -(TRunoff%qsur(iunit,nt) + TRunoff%wh(iunit,nt) / theDeltaT)  
    end if

    TRunoff%dwh(iunit,nt) = (TRunoff%qsur(iunit,nt) + TRunoff%ehout(iunit,nt))
    if (nt==1) then
       TRunoff%dno3h(iunit)  = (TRunoff%no3_runoff(iunit) + TRunoff%ehoutno3(iunit)) 
    end if
  end subroutine hillslopeRouting

!-----------------------------------------------------------------------

  subroutine subnetworkRouting(iunit,nt,theDeltaT)
  ! !DESCRIPTION: subnetwork channel routing
    implicit none    
    integer, intent(in) :: iunit,nt
    real(r8), intent(in) :: theDeltaT

!  !if(TUnit%tlen(iunit) <= 1e100_r8) then ! if no tributaries, not subnetwork channel routing
    if(TUnit%tlen(iunit) <= TUnit%hlen(iunit)) then ! if no tributaries, not subnetwork channel routing
       TRunoff%etout(iunit,nt) = -TRunoff%etin(iunit,nt)
       if (nt==1) then
          TRunoff%etoutno3(iunit) = -TRunoff%etinno3(iunit)
       end if 
    else
!     !TRunoff%vt(iunit,nt) = CRVRMAN(TUnit%tslp(iunit), TUnit%nt(iunit), TRunoff%rt(iunit,nt))
       TRunoff%vt(iunit,nt) = CRVRMAN_nosqrt(TUnit%tslpsqrt(iunit), TUnit%nt(iunit), TRunoff%rt(iunit,nt))
       TRunoff%etout(iunit,nt) = -TRunoff%vt(iunit,nt) * TRunoff%mt(iunit,nt)

       if (nt==1) then
          if (TRunoff%wt(iunit,nt) > 0._r8) then
              TRunoff%etoutno3(iunit) = -TRunoff%vt(iunit,nt) * TRunoff%mt(iunit,nt) * TRunoff%no3t(iunit) / TRunoff%wt(iunit,nt)
          else
              TRunoff%etoutno3(iunit) = -TRunoff%etinno3(iunit)  ! not sure!
          end if
          if(TRunoff%no3t(iunit) + (TRunoff%etinno3(iunit) + TRunoff%etoutno3(iunit)) * theDeltaT < TINYVALUE) then
             TRunoff%etoutno3(iunit) = -(TRunoff%etinno3(iunit) + TRunoff%no3t(iunit)/theDeltaT)
          end if
	   end if
	   
       if(TRunoff%wt(iunit,nt) + (TRunoff%etin(iunit,nt) + TRunoff%etout(iunit,nt)) * theDeltaT < TINYVALUE) then
          TRunoff%etout(iunit,nt) = -(TRunoff%etin(iunit,nt) + TRunoff%wt(iunit,nt)/theDeltaT)
          if(TRunoff%mt(iunit,nt) > 0._r8) then
             TRunoff%vt(iunit,nt) = -TRunoff%etout(iunit,nt)/TRunoff%mt(iunit,nt)
          end if
       end if
    end if
    TRunoff%dwt(iunit,nt) = TRunoff%etin(iunit,nt) + TRunoff%etout(iunit,nt)
    if (nt==1) then
       TRunoff%dno3t(iunit) = TRunoff%etinno3(iunit) + TRunoff%etoutno3(iunit)	
    end if

! check stability
!    if(TRunoff%vt(iunit,nt) < -TINYVALUE .or. TRunoff%vt(iunit,nt) > 30) then
!       write(iulog,*) "Numerical error in subnetworkRouting, ", iunit,nt,TRunoff%vt(iunit,nt)
!    end if

  end subroutine subnetworkRouting

!-----------------------------------------------------------------------

  subroutine mainchannelRouting(iunit, nt, theDeltaT, gindex_global, no3r_global, erout_global, eroutno3_global, mr_global, Ex_global, k_, kmax, m_, mmax, ns)
  ! !DESCRIPTION: main channel routing
    implicit none    
    integer,  intent(in) :: iunit, nt, k_,kmax,m_,mmax,ns
    integer,  intent(in) :: gindex_global(rtmlon*rtmlat) 
    real(r8), intent(in) :: theDeltaT
    real(r8), intent(in) :: no3r_global(rtmlon*rtmlat), erout_global(rtmlon*rtmlat), eroutno3_global(rtmlon*rtmlat)
    real(r8), intent(in) :: mr_global(rtmlon*rtmlat), Ex_global(rtmlon*rtmlat)

    if(Tctl%RoutingMethod == 1) then
       call Routing_KW(iunit, nt, theDeltaT, gindex_global, no3r_global, erout_global, eroutno3_global, mr_global, Ex_global, k_, kmax, m_, mmax, ns)
    else if(Tctl%RoutingMethod == 2) then
       call Routing_MC(iunit, nt, theDeltaT)
    else if(Tctl%RoutingMethod == 3) then
       call Routing_THREW(iunit, nt, theDeltaT)
    else if(Tctl%RoutingMethod == 4) then
       call Routing_DW(iunit, nt, theDeltaT)
    else
       call shr_sys_abort( "mosart: Please check the routing method! There are only 4 methods available." )
    end if

  end subroutine mainchannelRouting

!-----------------------------------------------------------------------

  subroutine Routing_KW(iunit, nt, theDeltaT, gindex_global, no3r_global, erout_global, eroutno3_global, mr_global, Ex_global, k_, kmax, m_, mmax, ns)
  ! !DESCRIPTION: classic kinematic wave routing method
    implicit none    
    
    integer, intent(in) :: iunit, nt,k_,kmax, m_,mmax,ns
    integer, intent(in) :: gindex_global(rtmlon*rtmlat) 
    real(r8), intent(in) :: theDeltaT
    real(r8), intent(in) :: no3r_global(rtmlon*rtmlat), erout_global(rtmlon*rtmlat), eroutno3_global(rtmlon*rtmlat)
    real(r8), intent(in) :: mr_global(rtmlon*rtmlat), Ex_global(rtmlon*rtmlat)
	
	integer  :: k, year, mon, day, ymd, tod, unitUp, numbers(4), gindexUp      ! time information
    real(r8) :: temp_gwl, temp_dwr, temp_gwl0
    real(r8) :: temp_Ex, temp_ExNum, ei, fi, gi, zi
    real(r8) :: temp_vf, temp_vfden, sinksource, rctden              ! Biotic uptake and denitrification rates [cm/s]
    real(r8) :: temp_advctn, temp_advctn2, temp_diffsn, temp_rctn1, temp_rctn2, rctnDecay 
    real(r8) :: alpha, beta, gamma

    character(len=*),parameter :: subname = '(Routing_KW) '
    numbers = (/12933,12934,12935,13093/)

    call get_curr_date(year, mon, day, tod)
    ymd = year*10000 + mon*100 + day

    ! estimate the inflow from upstream units
    TRunoff%erin(iunit,nt) = 0._r8
    if (nt==1) TRunoff%erinno3(iunit) = 0._r8

! tcraig, moved this out of the inner main channel loop to before main channel call
! now it's precomputed as TRunoff%eroutUp
!    do k=1,TUnit%nUp(iunit)
!       TRunoff%erin(iunit,nt) = TRunoff%erin(iunit,nt) - TRunoff%erout(TUnit%iUp(iunit,k),nt)
!    end do
    TRunoff%erin(iunit,nt) = TRunoff%erin(iunit,nt) - TRunoff%eroutUp(iunit,nt)
    if (nt==1) TRunoff%erinno3(iunit) = TRunoff%erinno3(iunit) - TRunoff%eroutno3Up(iunit)

    ! estimate the outflow
    if(TUnit%rlen(iunit) <= 0._r8) then ! no river network, no channel routing
       TRunoff%vr(iunit,nt) = 0._r8
       TRunoff%erout(iunit,nt) = -TRunoff%erin(iunit,nt)-TRunoff%erlateral(iunit,nt)

       if (nt==1) TRunoff%eroutno3(iunit) = -TRunoff%erinno3(iunit)-TRunoff%erlateralno3(iunit)

    else
       if(TUnit%areaTotal2(iunit)/TUnit%rwidth(iunit)/TUnit%rlen(iunit) > 1e6_r8) then
          TRunoff%erout(iunit,nt) = -TRunoff%erin(iunit,nt)-TRunoff%erlateral(iunit,nt)
          if (nt==1) TRunoff%eroutno3(iunit) = -TRunoff%erinno3(iunit)-TRunoff%erlateralno3(iunit)

       else
!        !TRunoff%vr(iunit,nt) = CRVRMAN(TUnit%rslp(iunit), TUnit%nr(iunit), TRunoff%rr(iunit,nt))
          TRunoff%vr(iunit,nt) = CRVRMAN_nosqrt(TUnit%rslpsqrt(iunit), TUnit%nr(iunit), TRunoff%rr(iunit,nt))
          TRunoff%erout(iunit,nt) = -TRunoff%vr(iunit,nt) * TRunoff%mr(iunit,nt)

          if (nt==1)  then
             if (TRunoff%wr(iunit,nt) > 0._r8) then 
                TRunoff%eroutno3(iunit) = -TRunoff%vr(iunit,nt) * TRunoff%mr(iunit,nt) * TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)
             else
                TRunoff%eroutno3(iunit) = -TRunoff%erinno3(iunit)-TRunoff%erlateralno3(iunit) ! not sure!!!
             end if 

             if(-TRunoff%eroutno3(iunit) > TINYVALUE .and. TRunoff%no3r(iunit) + &
               (TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)) * theDeltaT < TINYVALUE) then
               TRunoff%eroutno3(iunit) = -(TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%no3r(iunit) / theDeltaT)
             end if
          end  if
		  
          if(-TRunoff%erout(iunit,nt) > TINYVALUE .and. TRunoff%wr(iunit,nt) + &
             (TRunoff%erlateral(iunit,nt) + TRunoff%erin(iunit,nt) + TRunoff%erout(iunit,nt)) * theDeltaT < TINYVALUE) then
             TRunoff%erout(iunit,nt) = -(TRunoff%erlateral(iunit,nt) + TRunoff%erin(iunit,nt) + TRunoff%wr(iunit,nt) / theDeltaT)
             if(TRunoff%mr(iunit,nt) > 0._r8) then
                TRunoff%vr(iunit,nt) = -TRunoff%erout(iunit,nt) / TRunoff%mr(iunit,nt)
             end if
          end if

       end if
    end if

    temp_gwl = TRunoff%qgwl(iunit,nt) * TUnit%area(iunit) * TUnit%frac(iunit)
           
    TRunoff%dwr(iunit,nt) = TRunoff%erlateral(iunit,nt) + TRunoff%erin(iunit,nt) + TRunoff%erout(iunit,nt) + temp_gwl
    if (nt==1) then
        select case(no3numeric_option)
        case('sameasQ')
            TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)

        case('explicit')

            temp_Ex = LongiDisper(TRunoff%vr(iunit,nt), &
                                 TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                 TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt))

            if (TRunoff%wr(iunit,nt)>0._r8 .and. &
                temp_Ex<1e15_r8 .and. &
                TUnit%dnID(iunit)>0 .and. &
                TUnit%nUp(iunit)/=0) then ! dnID = -9999 ocn

               temp_ExNum = (TRunoff%vr(iunit,nt)**2_r8) * theDeltaT / 2._r8
			   if (TRunoff%no3r(iunit)>0._r8) then
                  temp_vf    = 0.01_r8 * (10._r8**(-0.462_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.206_r8)) ! 1000: gr/m3 -> Mu gr/lit
                  temp_vfden = 0.01_r8 * (10._r8**(-0.493_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.975_r8)) ! 0.01: cm/s -> m/s
               else
                  temp_vf    = 0._r8
                  temp_vfden = 0._r8
               endif 
               ! temp_advctn = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
               temp_advctn = - (TRunoff%vr(iunit,nt) * TRunoff%mr(iunit,nt) / TRunoff%wr(iunit,nt) / 2._r8) * &
                               (no3r_global(rtmCTL%dsig(iunit)) - (TRunoff%no3rUp(iunit)))
                               ! (no3r_global(rtmCTL%dsig(iunit)) - (TRunoff%no3rUp(iunit)/dble(max(TUnit%nUp(iunit),1))))

               ! temp_diffsn = (temp_Ex - temp_ExNum) * &
               ! temp_diffsn = (temp_Ex) * &
                             ! ((TRunoff%no3rUp(iunit)/dble(max(TUnit%nUp(iunit),1))) - 2._r8 * TRunoff%no3r(iunit) + no3r_global(rtmCTL%dsig(iunit))) * &
                             ! (TRunoff%mr(iunit,nt) / TRunoff%wr(iunit,nt))**2_r8

               temp_diffsn = (temp_Ex) * &
                             (TRunoff%no3rUp(iunit) - 2._r8 * TRunoff%no3r(iunit) + no3r_global(rtmCTL%dsig(iunit))) * &
                             (TRunoff%mr(iunit,nt) / TRunoff%wr(iunit,nt))**2_r8


               temp_rctn1 = (temp_vf / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)
               temp_rctn2 = (temp_vfden / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)

               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + temp_advctn + temp_diffsn !- temp_rctn1 - temp_rctn2

               ! if (masterproc .and. (iunit==28 .or. iunit==16)) then
               ! if (masterproc .and. (iunit==28)) then
               ! if (iunit==2118 .or. iunit==6322) then
                   ! write(iulog,'(a50, i10, i5, i10, i6, i10)') ' iunit, mask, date, tod, tod+Dt, dsig', iunit, TUnit%mask(iunit), ymd, &
                        ! tod, tod+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_)), rtmCTL%dsig(iunit)
                   ! write(iulog, '(a50, i10, f20.6, f20.6, f20.6, f20.6)') ' iunit, advctn, diffsn, rctn1, rctn1', iunit, &
                       ! temp_advctn,  temp_diffsn, temp_rctn1, temp_rctn2
                   ! write(iulog, '(a50, i10, f5.2, f20.6, f20.6, f20.6)') ' iunit, nup, eroutno3Up, no3r, no3r_glob(Dn)', iunit, dble(max(TUnit%nUp(iunit),1)),&
                       ! TRunoff%eroutno3Up(iunit),  TRunoff%no3r(iunit), no3r_global(rtmCTL%dsig(iunit))
                   ! write(iulog, '(a50, i10, f20.6, f20.6, f20.6, f20.6)') ' iunit, temp_Ex, temp_ExNum, temp_vf, temp_vfden', iunit, &
                       ! temp_Ex,  temp_ExNum, temp_vf, temp_vfden
                   ! write(iulog,'(a50, i10, f10.2,f22.6,f22.6,ES15.5)') ' iunit, Dt, Area, Ex, Ratio: ', iunit, theDeltaT, TUnit%area(iunit), &
                        ! temp_Ex, (TUnit%area(iunit)/2._r8/temp_Ex)
                   ! write(iulog,*) ' '
               ! endif
            else
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
            end if 

        case('explicitBak')
            unitUp = Tunit%maxUp(iunit)
            temp_Ex = LongiDisper(TRunoff%vr(iunit,nt), &
                                 TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                 TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt))

            if (TRunoff%wr(iunit,nt)>0._r8 .and. &
                TUnit%rlen(iunit)>0._r8 .and. &
                temp_Ex<1e10_r8 .and. & 
                TUnit%dnID(iunit)>0 .and. &
                TUnit%nUp(iunit)/=0) then ! dnID = -9999 ocn ! TRunoff%ExUp(iunit)<1e10_r8 .and. &

			   if (TRunoff%no3r(iunit)>0._r8) then
                  temp_vf    = 0.01_r8 * (10._r8**(-0.462_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.206_r8)) ! 1000: gr/m3 -> Mu gr/lit
                  temp_vfden = 0.01_r8 * (10._r8**(-0.493_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.975_r8)) ! 0.01: cm/s -> m/s
               else
                  temp_vf    = 0._r8
                  temp_vfden = 0._r8
               endif 

                temp_rctn1 = (temp_vf / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)
                temp_rctn2 = (temp_vfden / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)
               
                temp_advctn = (-TRunoff%eroutUp(iunit,nt)*TRunoff%no3rUp(iunit)+TRunoff%erout(iunit,nt)*TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)

                ! temp_diffsn = (TRunoff%mr(iunit,nt)*temp_Ex)*(no3r_global(rtmCTL%dsig(iunit))-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)+ &
                              ! (TRunoff%eroutAreaUp(iunit)*TRunoff%ExUp(iunit))*(TRunoff%no3rUp(iunit)-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)      
                temp_diffsn = (TRunoff%mr(iunit,nt)*temp_Ex)*(no3r_global(rtmCTL%dsig(iunit))-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)+ &
                              (mr_global(gindex_global(unitUp))*Ex_global(gindex_global(unitUp)))*(no3r_global(gindex_global(unitUp))-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)    


                TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + temp_advctn !+ temp_diffsn !- temp_rctn1 - temp_rctn2

               ! if (iunit==2118 .or. iunit==6322) then
                   ! write(iulog,'(a50, i10, i10, i10, i10, i10, i10)') ' iunit, mask, date, tod, tod+Dt, dsig', iunit, TUnit%mask(iunit), ymd, &
                        ! tod, tod+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_)), rtmCTL%dsig(iunit)
                   ! write(iulog, '(a50, i10, ES15.5, ES15.5, ES15.5, ES15.5)') ' iunit, advctn, diffsn, rctn1, rctn1', iunit, &
                       ! temp_advctn,  temp_diffsn, temp_rctn1, temp_rctn2
                   ! write(iulog, '(a50, i10, i10, ES15.5, ES15.5, ES15.5)') ' iunit, nup, no3rUp, no3r, no3r_glob(Dn)', iunit, TUnit%nUp(iunit),&
                       ! TRunoff%no3rUp(iunit),  TRunoff%no3r(iunit), no3r_global(rtmCTL%dsig(iunit))
                   ! write(iulog, '(a50, i10, ES15.5, ES15.5)') ' iunit, eroutUp, eroutAreaUp', iunit, &
                       ! TRunoff%eroutUp(iunit,nt),  TRunoff%eroutAreaUp(iunit)
                   ! write(iulog, '(a50, i10, ES15.5, ES15.5, ES15.5, ES15.5)') ' iunit, temp_Ex, ExUp, temp_vf, temp_vfden', iunit, &
                       ! temp_Ex,  TRunoff%ExUp(iunit), temp_vf, temp_vfden
                   ! write(iulog,'(a50, i10, f10.2,f22.6,ES15.5,ES15.5)') ' iunit, Dt, Area, Ex, Ratio: ', iunit, theDeltaT, TUnit%area(iunit), &
                        ! temp_Ex, (TUnit%rlen(iunit)**2._r8/2._r8/temp_Ex)
                   ! write(iulog,*) ' '
                   ! call shr_sys_flush(iulog)
               ! endif



            else
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
            end if 	

        case('explicitFTCS')
            unitUp = Tunit%maxUp(iunit)
            gindexUp = gindex_global(unitUp)

            temp_Ex = LongiDisper(TRunoff%vr(iunit,nt), &
                                 TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                 TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt))

            if (TRunoff%wr(iunit,nt)>0._r8 .and. &
                TUnit%rlen(iunit)>0._r8 .and. &
                TUnit%dnID(iunit)>0 .and. &
                TUnit%nUp(iunit)>0) then ! dnID = -9999 ocn ! TRunoff%ExUp(iunit)<1e10_r8 .and. .not. isnan(temp_Ex) .and. & 

			   if (TRunoff%no3r(iunit)>0._r8) then
                  temp_vf    = 0.01_r8 * (10._r8**(-0.462_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.206_r8)) ! 1000: gr/m3 -> Mu gr/lit
                  temp_vfden = 0.01_r8 * (10._r8**(-0.493_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.975_r8)) ! 0.01: cm/s -> m/s
               else
                  temp_vf    = 0._r8
                  temp_vfden = 0._r8
               endif

                temp_rctn1 = (temp_vf / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)
                temp_rctn2 = (temp_vfden / TRunoff%yr(iunit,nt)) * TRunoff%no3r(iunit)
               
                temp_advctn = (-erout_global(gindexUp)*no3r_global(gindexUp)+erout_global(rtmCTL%dsig(iunit))*no3r_global(rtmCTL%dsig(iunit)))/2._r8/TRunoff%wr(iunit,nt)
                ! temp_advctn2 = (-TRunoff%eroutUp(iunit,nt)*TRunoff%no3rUp(iunit)+TRunoff%erout(iunit,nt)*TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)
                temp_advctn2 = (-erout_global(gindexUp)*no3r_global(gindexUp)+TRunoff%erout(iunit,nt)*TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)
				
                temp_diffsn = (TRunoff%mr(iunit,nt)*temp_Ex)*(no3r_global(rtmCTL%dsig(iunit))-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)+ &
                              (mr_global(gindexUp)*Ex_global(gindexUp))*(no3r_global(gindexUp)-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)    

                sinksource = - TRunoff%eroutno3Up(iunit) + eroutno3_global(gindexUp)

                TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + temp_advctn  + sinksource + temp_diffsn - temp_rctn2

               ! if (iunit==2118 .or. iunit==6322) then
               ! if (iunit==14628) then
               if (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit))) then

                   write(iulog,'(a70,i10, i10, i10, i10)') 'iunit, ymd, tod-10800, tod-10800+Dt:', &
                        iunit, ymd, tod-10800, tod-10800+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_))

                   write(iulog,'(a70, i10, i10, i10, i10, i10, i10, i10)') 'iunit, gindex, ID, dnID, dsig, gindexUp, nUp:', &
                        iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), rtmCTL%dsig(iunit), gindexUp, TUnit%nUp(iunit)

                   write(iulog,'(a70, i8, ES15.5, ES15.5)') 'iunit, rlen, wr: ', &
                        iunit, TUnit%rlen(iunit), TRunoff%wr(iunit,nt)

                   write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, eroutno3Up, eroutno3_glo_uniUp, eroutno3, eroutno3_glo_dsig', iunit, &
                       TRunoff%eroutno3Up(iunit), eroutno3_global(gindexUp), TRunoff%eroutno3(iunit), eroutno3_global(rtmCTL%dsig(iunit)) 

                   write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, no3rUp, no3r_global_unitUp, no3r, no3r_global_dsig', iunit, &
                       TRunoff%no3rUp(iunit), no3r_global(gindexUp), TRunoff%no3r(iunit), no3r_global(rtmCTL%dsig(iunit)) 

                   write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, eroutUp, erout_glo_uniUp, erout, erout_glo_dsig', iunit, &
                       TRunoff%eroutUp(iunit,nt), erout_global(gindexUp), TRunoff%erout(iunit,nt), erout_global(rtmCTL%dsig(iunit))

                   write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5)') 'iunit, temp_Ex, Ex_glo_uniUp, erlateralno3', iunit, &
                       temp_Ex, Ex_global(gindexUp),  TRunoff%erlateralno3(iunit)

                   write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, advCent, advBak, diffsn, rctTot, rctden, sinsour', iunit, &
                       temp_advctn,  temp_advctn2, temp_diffsn, temp_rctn1, temp_rctn2, sinksource

                   write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+advctn2+diffsn-rctden+sinksource', iunit, &
                       TRunoff%erlateralno3(iunit) + temp_advctn2 + temp_diffsn - temp_rctn2 + sinksource

                   write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+advctn+diffsn-rctden+sinksource', iunit, &
                       TRunoff%erlateralno3(iunit) + temp_advctn + temp_diffsn - temp_rctn2 + sinksource

                   write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+erinno3+eroutno3', iunit, &
                       TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)

                   write(iulog,*) ' '
                   call shr_sys_flush(iulog)
               endif
            else
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
            end if


        case('explicitBakward')
            unitUp = Tunit%maxUp(iunit)
            gindexUp = gindex_global(unitUp)

            temp_Ex = LongiDisper(TRunoff%vr(iunit,nt), &
                                 TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                 TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt))

            if (TRunoff%wr(iunit,nt)>0._r8 .and. &
                TUnit%rlen(iunit)>0._r8 .and. &
                TUnit%dnID(iunit)>0 .and. &
                TUnit%nUp(iunit)>0) then ! dnID = -9999 ocn ! TRunoff%ExUp(iunit)<1e10_r8 .and. .not. isnan(temp_Ex) .and. & 

			   if (TRunoff%no3r(iunit)>0._r8) then
                  temp_vf    = 0.01_r8 * (10._r8**(-0.462_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.206_r8)) ! 1000: gr/m3 -> Mu gr/lit
                  temp_vfden = 0.01_r8 * (10._r8**(-0.493_r8*log10((TRunoff%no3r(iunit) / TRunoff%wr(iunit,nt)) * 1000._r8)-2.975_r8)) ! 0.01: cm/s -> m/s
               else
                  temp_vf    = 0._r8
                  temp_vfden = 0._r8
               endif

                temp_rctn1 = (temp_vf / TRunoff%yr(iunit,nt)) !* TRunoff%no3r(iunit)
                temp_rctn2 = (temp_vfden / TRunoff%yr(iunit,nt)) !* TRunoff%no3r(iunit)
               
                temp_advctn = (-erout_global(gindexUp)*no3r_global(gindexUp)+TRunoff%erout(iunit,nt)*TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)
				
                temp_diffsn = (TRunoff%mr(iunit,nt)*temp_Ex)*(no3r_global(rtmCTL%dsig(iunit))-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)+ &
                              (mr_global(gindexUp)*Ex_global(gindexUp))*(no3r_global(gindexUp)-TRunoff%no3r(iunit))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)    

                sinksource = - TRunoff%eroutno3Up(iunit) + eroutno3_global(gindexUp)

               alpha = (erout_global(gindexUp) - TRunoff%erout(iunit,nt))/TRunoff%wr(iunit,nt)
               beta  = (TRunoff%mr(iunit,nt)*temp_Ex + mr_global(gindexUp)*Ex_global(gindexUp))/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)
               gamma = (-erout_global(gindexUp) - TRunoff%erout(iunit,nt))/2._r8/TRunoff%wr(iunit,nt)

               ! rctden     = temp_rctn2 * (TRunoff%no3r(iunit) + (TRunoff%erlateralno3(iunit) + temp_advctn  + sinksource + temp_diffsn) * theDeltaT)

               rctnDecay  = temp_rctn2
               if (alpha >=0._r8) rctnDecay  = min(temp_rctn2, alpha)

               rctden     = min(rctnDecay * (TRunoff%no3r(iunit)), TRunoff%no3r(iunit)/theDeltaT + (TRunoff%erlateralno3(iunit) + temp_advctn  + sinksource + temp_diffsn))
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + temp_advctn  + sinksource + temp_diffsn - rctden

               ! if (iunit==2118 .or. iunit==6322) then
               ! if (iunit==14628) then
               ! if (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit))) then

                   ! write(iulog,'(a70,i10, i10, i10, i10)') 'iunit, ymd, tod-10800, tod-10800+Dt:', &
                        ! iunit, ymd, tod-10800, tod-10800+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_))

                   ! write(iulog,'(a70, i10, i10, i10, i10, i10, i10, i10)') 'iunit, gindex, ID, dnID, dsig, gindexUp, nUp:', &
                        ! iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), rtmCTL%dsig(iunit), gindexUp, TUnit%nUp(iunit)

                   ! write(iulog,'(a70, i8, ES15.5, ES15.5)') 'iunit, rlen, wr: ', &
                        ! iunit, TUnit%rlen(iunit), TRunoff%wr(iunit,nt)

                   ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, eroutno3Up, eroutno3_glo_uniUp, eroutno3, eroutno3_glo_dsig', iunit, &
                       ! TRunoff%eroutno3Up(iunit), eroutno3_global(gindexUp), TRunoff%eroutno3(iunit), eroutno3_global(rtmCTL%dsig(iunit)) 

                   ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, no3rUp, no3r_global_unitUp, no3r, no3r_global_dsig', iunit, &
                       ! TRunoff%no3rUp(iunit), no3r_global(gindexUp), TRunoff%no3r(iunit), no3r_global(rtmCTL%dsig(iunit)) 

                   ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, eroutUp, erout_glo_uniUp, erout, erout_glo_dsig', iunit, &
                       ! TRunoff%eroutUp(iunit,nt), erout_global(gindexUp), TRunoff%erout(iunit,nt), erout_global(rtmCTL%dsig(iunit))

                   ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5)') 'iunit, temp_Ex, Ex_glo_uniUp, erlateralno3', iunit, &
                       ! temp_Ex, Ex_global(gindexUp),  TRunoff%erlateralno3(iunit)

                   ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, advBak, diffsn, rctn1, rctn2, rctden, sinsour', iunit, &
                       ! temp_advctn, temp_diffsn, temp_rctn1, temp_rctn2, rctden, sinksource

                   ! write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+advctn+diffsn-rctden+sinksource', iunit, &
                       ! TRunoff%erlateralno3(iunit) + temp_advctn + temp_diffsn - temp_rctn2 + sinksource

                   ! write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+erinno3+eroutno3', iunit, &
                       ! TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)

                   ! write(iulog,*) ' '
                   ! call shr_sys_flush(iulog)
               ! endif

               ! if ((min(temp_rctn2, max(alpha, 0._r8))>alpha) .or. (theDeltaT>1._r8/(beta+gamma+temp_rctn2/2._r8))) then
               rtmCTL%nTstep(iunit) = rtmCTL%nTstep(iunit) + 1
               if ((rctnDecay>alpha) .or. (theDeltaT>1._r8/(beta+gamma+temp_rctn2/2._r8))) then
                   rtmCTL%nInstable(iunit) = rtmCTL%nInstable(iunit) + 1

                  ! write(iulog,'(a70)') 'mosart: Stability Issue in main channel NO3:'
                  ! write(iulog,'(a70, i10, i10, i10, i10, i10, i10, i10)') 'iunit, gindex, ID, dnID, dsig, gindexUp, nUp:', &
                        ! iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), rtmCTL%dsig(iunit), gindexUp, TUnit%nUp(iunit)
                  ! write(iulog, '(a70, i10, ES15.4, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, rctn2, rctnDecay, alpha, Dt, 1/(beta+gamma+rctn2/2): ', iunit, &
                                 ! temp_rctn2, rctnDecay, alpha, theDeltaT, 1._r8/(beta+gamma+temp_rctn2/2._r8)
                  ! write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, eroutUp, erout_glo_uniUp, erout, erout_glo_dsig', iunit, &
                                 ! TRunoff%eroutUp(iunit,nt), erout_global(gindexUp), TRunoff%erout(iunit,nt), erout_global(rtmCTL%dsig(iunit))
                  ! call shr_sys_abort('mosart: Stability Issue in main channel NO3!')
               end if
            else
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
            end if
              
        case('implicit')

            temp_Ex = LongiDisper(TRunoff%vr(iunit,nt), &
                                 TUnit%nr(iunit), TUnit%rwidth(iunit), &
                                 TRunoff%yr(iunit,nt),TRunoff%rr(iunit,nt))		
            if (TRunoff%wr(iunit,nt)>0._r8 .and. &
                temp_Ex<1e15_r8 .and. &
                TUnit%dnID(iunit)>0 .and. &
                TUnit%nUp(iunit)/=0) then ! dnID = -9999 ocn

                ei = -theDeltaT/TRunoff%wr(iunit,nt)*(TRunoff%eroutAreaUp(iunit)*TRunoff%ExUp(iunit)/TUnit%rlen(iunit)+TRunoff%eroutUp(iunit,nt))
                fi = 1._r8 + &
                     (TRunoff%eroutAreaUp(iunit)*TRunoff%ExUp(iunit)+TRunoff%mr(iunit,nt)*temp_Ex)*theDeltaT/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit)+ &
                      TRunoff%erout(iunit,nt)*theDeltaT/TRunoff%wr(iunit,nt)
                gi = -(TRunoff%mr(iunit,nt)*temp_Ex*theDeltaT/TRunoff%wr(iunit,nt)/TUnit%rlen(iunit))
                zi = TRunoff%no3r(iunit) + TRunoff%erlateralno3(iunit)*theDeltaT


            else
               TRunoff%dno3r(iunit) = TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)
            end if 		
        case default
            call shr_sys_abort('MOSART :: the NO3 scheme must be specified !')
		
		end select

        ! Stability check
        if ((TUnit%rlen(iunit)**2._r8/2._r8/temp_Ex)<theDeltaT) then 
                write(iulog,*) 'mosart: Stability Issue in main channel NO3: DT>DX^2/2Ex', iunit, nt
                call shr_sys_flush(iulog)
        end if

       ! if(((TRunoff%no3r(iunit)/theDeltaT &
            ! + TRunoff%dno3r(iunit)) < -TINYVALUE) .and. ymd==10101 .and. tod==10800) then
       ! if((TRunoff%no3r(iunit)/theDeltaT &
            ! + TRunoff%dno3r(iunit)) < -TINYVALUE .and. iunit==14628) then
       if((TRunoff%no3r(iunit)/theDeltaT &
            + TRunoff%dno3r(iunit)) < -TINYVALUE) then
       ! if (iunit==3342) then !  .and. (ANY(numbers==TUnit%ID0(iunit)) .or. ANY(numbers==TUnit%dnID(iunit)))
          write(iulog, '(a70, i10, i10, i8, i8, i8)') 'mosart: ERROR NO3 going negative: iunit, gindex, ID, dnID, nUp:', &
                       iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), TUnit%nUp(iunit) 
       ! endif

          write(iulog, '(a70, i10, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, dno3r, erlateralno3, erinno3, eroutno3', iunit, TRunoff%dno3r(iunit), &
               TRunoff%erlateralno3(iunit), TRunoff%erinno3(iunit), TRunoff%eroutno3(iunit)

          write(iulog, '(a70, i10, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, no3r, theDeltaT, no3r/theDeltaT+dno3r, -TINYVALUE', iunit, &
                TRunoff%no3r(iunit), theDeltaT, TRunoff%no3r(iunit)/theDeltaT+TRunoff%dno3r(iunit), -TINYVALUE

          ! write(iulog, '(a50, i10, i10, i6)') 'mosart: iunit, nt, nUp', iunit, nt, TUnit%nUp(iunit) 
          ! write(iulog, '(a50, i10, i10, i6, i10, i10, i10)') 'iunit, model date, tod, tod+Dt, ID, dnID', iunit, ymd, &
                        ! tod, tod+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_)), TUnit%ID0(iunit), TUnit%dnID(iunit)
          ! write(iulog, '(a50, i10, ES15.4, ES15.4, ES15.4)') 'iunit, no3r, no3r/Dt, dno3r', iunit, TRunoff%no3r(iunit), &
               ! TRunoff%no3r(iunit)/theDeltaT, TRunoff%dno3r(iunit)
          ! write(iulog, '(a50, i10, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, advctn, diffsn, rctn1, rctn1', iunit, &
                       ! temp_advctn,  temp_diffsn, temp_rctn1, temp_rctn2
          ! write(iulog, '(a50, i10, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, erlateralno3, eroutUp, no3rUp, no3rDn', iunit, &
                       ! TRunoff%erlateralno3(iunit), TRunoff%eroutUp(iunit, nt), TRunoff%no3rUp(iunit), no3r_global(rtmCTL%dsig(iunit))
          ! write(iulog, '(a50, i10, ES15.4, ES15.4, ES15.4, ES15.4)') 'iunit, temp_Ex, temp_ExNum, temp_vf, temp_vfden', iunit, &
                       ! temp_Ex,  temp_ExNum, temp_vf, temp_vfden
          ! write(iulog, '(a50, i10, f10.2, f20.6, f20.6, ES15.4)') 'iunit, Dt, Area, Ex, Ratio', iunit, theDeltaT, TUnit%area(iunit), &
                        ! temp_Ex, (TUnit%area(iunit)/2._r8/temp_Ex)


           write(iulog,'(a70,i10, i10, i10, i10)') 'iunit, ymd, tod-10800, tod-10800+Dt:', &
                        iunit, ymd, tod-10800, tod-10800+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_))

           write(iulog,'(a70, i10, i10, i10, i10, i10, i10, i10)') 'iunit, gindex, ID, dnID, dsig, gindexUp, nUp:', &
                        iunit, rtmCTL%gindex(iunit), TUnit%ID0(iunit), TUnit%dnID(iunit), rtmCTL%dsig(iunit), gindexUp, TUnit%nUp(iunit)

           write(iulog,'(a70, i8, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, rlen, wr, yr, temp_vfden: ', &
                        iunit, TUnit%rlen(iunit), TRunoff%wr(iunit,nt), TRunoff%yr(iunit,nt), temp_vfden

           write(iulog, '(a70, i10, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5, ES15.5)') 'iunit, advBak, diffsn, rctn1, rctn2, rctden, sinsour', iunit, &
                       temp_advctn, temp_diffsn, temp_rctn1, temp_rctn2, rctden, sinksource

           write(iulog, '(a70, i10, ES15.5, ES15.5)') 'iunit, temp_rctn2*no3r, no3r+(erlateralno3+advctn+sinsour+diffsn)DT', iunit, &
                       temp_rctn2 * (TRunoff%no3r(iunit)), TRunoff%no3r(iunit) + (TRunoff%erlateralno3(iunit) + temp_advctn  + sinksource + temp_diffsn) * theDeltaT

           write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+advctn+diffsn-rctden+sinksource', iunit, &
                       TRunoff%erlateralno3(iunit) + temp_advctn + temp_diffsn - temp_rctn2 + sinksource

           write(iulog, '(a70, i10, ES15.5)') 'iunit, erlateralno3+erinno3+eroutno3', iunit, &
                       TRunoff%erlateralno3(iunit) + TRunoff%erinno3(iunit) + TRunoff%eroutno3(iunit)

          write(iulog,*) ' '
          call shr_sys_flush(iulog)

        endif
    end if

    if((TRunoff%wr(iunit,nt)/theDeltaT &
         + TRunoff%dwr(iunit,nt)) < -TINYVALUE) then
       write(iulog,*) 'mosart: ERROR main channel going negative: ', iunit, nt 
       write(iulog,*) theDeltaT, TRunoff%wr(iunit,nt), &
            TRunoff%wr(iunit,nt)/theDeltaT, TRunoff%dwr(iunit,nt), temp_gwl
       write(iulog,*) ' '
       !       call shr_sys_abort('mosart: ERROR main channel going negative')
    endif

    ! if (tod+int(theDeltaT*(kmax*mmax*(ns-1)+kmax*(m_-1)+k_))>11500) call shr_sys_abort('mosart: Stop here!')

! check for stability
!    if(TRunoff%vr(iunit,nt) < -TINYVALUE .or. TRunoff%vr(iunit,nt) > 30) then
!       write(iulog,*) "Numerical error inRouting_KW, ", iunit,nt,TRunoff%vr(iunit,nt)
!    end if

! check for negative wr
!    if(TRunoff%wr(iunit,nt) > 1._r8 .and. (TRunoff%wr(iunit,nt)/theDeltaT + TRunoff%dwr(iunit,nt))/TRunoff%wr(iunit,nt) < -TINYVALUE) then
!       write(iulog,*) 'negative wr!', TRunoff%wr(iunit,nt), TRunoff%dwr(iunit,nt), temp_dwr, temp_gwl, temp_gwl0, theDeltaT
!       stop          
!    end if 

  end subroutine Routing_KW

!-----------------------------------------------------------------------

  subroutine Routing_MC(iunit, nt, theDeltaT)
  ! !DESCRIPTION: Muskingum-Cunge routing method
    implicit none    
    integer, intent(in) :: iunit, nt   
    real(r8), intent(in) :: theDeltaT
   
  end subroutine Routing_MC

!-----------------------------------------------------------------------

  subroutine Routing_THREW(iunit, nt, theDeltaT)
  ! !DESCRIPTION: kinematic wave routing method from THREW model
    implicit none    
    integer, intent(in) :: iunit, nt
    real(r8), intent(in) :: theDeltaT
   
  end subroutine Routing_THREW

!-----------------------------------------------------------------------

  subroutine Routing_DW(iunit, nt, theDeltaT)
  ! !DESCRIPTION: classic diffusion wave routing method
    implicit none    
    integer, intent(in) :: iunit, nt
    real(r8), intent(in) :: theDeltaT
   
  end subroutine Routing_DW

!-----------------------------------------------------------------------

  subroutine updateState_hillslope(iunit,nt)
  ! !DESCRIPTION: update the state variables at hillslope
    implicit none    
    integer, intent(in) :: iunit, nt

    TRunoff%yh(iunit,nt) = TRunoff%wh(iunit,nt) !/ TUnit%area(iunit) / TUnit%frac(iunit)

  end subroutine updateState_hillslope

!-----------------------------------------------------------------------

  subroutine updateState_subnetwork(iunit,nt)
  ! !DESCRIPTION: update the state variables in subnetwork channel
    implicit none    
    integer, intent(in) :: iunit,nt

       if(TUnit%tlen(iunit) > 0._r8 .and. TRunoff%wt(iunit,nt) > 0._r8) then
          TRunoff%mt(iunit,nt) = GRMR(TRunoff%wt(iunit,nt), TUnit%tlen(iunit)) 
          TRunoff%yt(iunit,nt) = GRHT(TRunoff%mt(iunit,nt), TUnit%twidth(iunit))
          TRunoff%pt(iunit,nt) = GRPT(TRunoff%yt(iunit,nt), TUnit%twidth(iunit))
          TRunoff%rt(iunit,nt) = GRRR(TRunoff%mt(iunit,nt), TRunoff%pt(iunit,nt))
       else
          TRunoff%mt(iunit,nt) = 0._r8
          TRunoff%yt(iunit,nt) = 0._r8
          TRunoff%pt(iunit,nt) = 0._r8
          TRunoff%rt(iunit,nt) = 0._r8
       end if
  end subroutine updateState_subnetwork

!-----------------------------------------------------------------------

  subroutine updateState_mainchannel(iunit, nt)
  ! !DESCRIPTION: update the state variables in main channel
    implicit none    
    integer, intent(in) :: iunit, nt

       if(TUnit%rlen(iunit) > 0._r8 .and. TRunoff%wr(iunit,nt) > 0._r8) then
          TRunoff%mr(iunit,nt) = GRMR(TRunoff%wr(iunit,nt), TUnit%rlen(iunit)) 
          TRunoff%yr(iunit,nt) = GRHR(TRunoff%mr(iunit,nt), TUnit%rwidth(iunit), TUnit%rwidth0(iunit), TUnit%rdepth(iunit))
          TRunoff%pr(iunit,nt) = GRPR(TRunoff%yr(iunit,nt), TUnit%rwidth(iunit), TUnit%rwidth0(iunit), TUnit%rdepth(iunit))
          TRunoff%rr(iunit,nt) = GRRR(TRunoff%mr(iunit,nt), TRunoff%pr(iunit,nt))
       else
          TRunoff%mr(iunit,nt) = 0._r8
          TRunoff%yr(iunit,nt) = 0._r8
          TRunoff%pr(iunit,nt) = 0._r8
          TRunoff%rr(iunit,nt) = 0._r8
       end if
  end subroutine updateState_mainchannel

!-----------------------------------------------------------------------
    
  function CRVRMAN(slp_, n_, rr_) result(v_)
  ! Function for calculating channel velocity according to Manning's equation.
    implicit none
    real(r8), intent(in) :: slp_, n_, rr_ ! slope, manning's roughness coeff., hydraulic radius
    real(r8)             :: v_            ! v_ is  discharge
    
    real(r8) :: ftemp,vtemp

    if(rr_ <= 0._r8) then
       v_ = 0._r8
    else
!tcraig, original code
!       ftemp = 2._r8/3._r8
!       v_ = (rr_**ftemp) * sqrt(slp_) / n_  
!tcraig, produces same answer as original in same time
!       v_ = (rr_**(2._r8/3._r8)) * sqrt(slp_) / n_  

!tcraig, this is faster but NOT bit-for-bit
       v_ = ((rr_*rr_)**(1._r8/3._r8)) * sqrt(slp_) / n_

!debug       if (abs(vtemp - v_)/vtemp > 1.0e-14) then
!debug          write(iulog,*) 'tcx check crvrman ',vtemp, v_
!debug       endif
    end if
    return
  end function CRVRMAN

!-----------------------------------------------------------------------
    
  function CRVRMAN_nosqrt(sqrtslp_, n_, rr_) result(v_)
  ! Function for calculating channel velocity according to Manning's equation.
    implicit none
    real(r8), intent(in) :: sqrtslp_, n_, rr_ ! sqrt(slope), manning's roughness coeff., hydraulic radius
    real(r8)             :: v_            ! v_ is  discharge
    
    real(r8) :: ftemp, vtemp

    if(rr_ <= 0._r8) then
       v_ = 0._r8
    else
!tcraig, original code
!       ftemp = 2._r8/3._r8
!       v_ = (rr_**ftemp) * sqrtslp_ / n_  
!tcraig, produces same answer as original in same time
!       v_ = (rr_**(2._r8/3._r8)) * sqrtslp_ / n_  

!tcraig, this is faster but NOT bit-for-bit
       v_ = ((rr_*rr_)**(1._r8/3._r8)) * sqrtslp_ / n_

!debug       if (abs(vtemp - v_)/vtemp > 1.0e-14) then
!debug          write(iulog,*) 'tcx check crvrman_nosqrt ',vtemp, v_
!debug       endif
    end if
    return
  end function CRVRMAN_nosqrt

!-----------------------------------------------------------------------
    
  function LongiDisper(U_, n_, B_, H_,rr_) result(Kx_)

  ! Function for calculating channel longitudinal dispersion coefficient.
  ! Based on the engineering/geomorphological estimate in Deng. et al. (2001)
 
    implicit none
    real(r8), intent(in) :: U_, n_, B_, H_, rr_ ! mean channel velocity, manning's roughness coeff., 
                                                ! Channel width, the cross-sectionally averaged depth
                                                ! hydraulic radius
    real(r8)             :: Kx_                 ! Kx_ is longitudinal dispersion [m2/sec]
    
    real(r8) :: eps_t0, u_star

    if (U_ == 0._r8) then
       	Kx_ = 0._r8
    else
        u_star = U_ * (n_/1._r8) * ((9.807_r8*((rr_)**(-1._r8/3._r8)))**0.5_r8)
        eps_t0 = 0.145_r8 + (1._r8/3520._r8)*(U_/u_star)*((B_/H_)**1.38_r8)

        Kx_ = (0.15_r8/8._r8/eps_t0) * ((B_/H_)**(5._r8/3._r8)) *((U_/u_star)**2._r8) * H_ * u_star
    end if

    return
  end function LongiDisper

!-----------------------------------------------------------------------

  function CREHT(hslp_, nh_, Gxr_, yh_) result(eht_)
  ! Function for overland from hillslope into the sub-network channels
    implicit none
    real(r8), intent(in) :: hslp_, nh_, Gxr_, yh_ ! topographic slope, manning's roughness coeff., drainage density, overland flow depth
    real(r8)                   :: eht_            ! velocity, specific discharge
    
    real(r8) :: vh_
    vh_ = CRVRMAN(hslp_,nh_,yh_)
    eht_ = Gxr_*yh_*vh_
    return
  end function CREHT

!-----------------------------------------------------------------------

  function CREHT_nosqrt(sqrthslp_, nh_, Gxr_, yh_) result(eht_)
  ! Function for overland from hillslope into the sub-network channels
    implicit none
    real(r8), intent(in) :: sqrthslp_, nh_, Gxr_, yh_ ! topographic slope, manning's roughness coeff., drainage density, overland flow depth
    real(r8)                   :: eht_            ! velocity, specific discharge
    
    real(r8) :: vh_
    vh_ = CRVRMAN_nosqrt(sqrthslp_,nh_,yh_)
    eht_ = Gxr_*yh_*vh_
    return
  end function CREHT_nosqrt

!-----------------------------------------------------------------------

  function GRMR(wr_, rlen_) result(mr_)
  ! Function for estimate wetted channel area
    implicit none
    real(r8), intent(in) :: wr_, rlen_      ! storage of water, channel length
    real(r8)             :: mr_             ! wetted channel area
    
    mr_ = wr_ / rlen_
    return
  end function GRMR
  
!-----------------------------------------------------------------------

  function GRHT(mt_, twid_) result(ht_)
  ! Function for estimating water depth assuming rectangular channel
    implicit none
    real(r8), intent(in) :: mt_, twid_      ! wetted channel area, channel width
    real(r8)             :: ht_             ! water depth
    
    if(mt_ <= TINYVALUE) then
       ht_ = 0._r8
    else
       ht_ = mt_ / twid_
    end if
    return
  end function GRHT

!-----------------------------------------------------------------------

  function GRPT(ht_, twid_) result(pt_)
  ! Function for estimating wetted perimeter assuming rectangular channel
    implicit none
    real(r8), intent(in) :: ht_, twid_      ! water depth, channel width
    real(r8)             :: pt_             ! wetted perimeter
    
    if(ht_ <= TINYVALUE) then
       pt_ = 0._r8
    else
       pt_ = twid_ + 2._r8 * ht_
    end if
    return
  end function GRPT

!-----------------------------------------------------------------------

  function GRRR(mr_, pr_) result(rr_)
  ! Function for estimating hydraulic radius
    implicit none
    real(r8), intent(in) :: mr_, pr_        ! wetted area and perimeter
    real(r8)             :: rr_             ! hydraulic radius
    
    if(pr_ <= TINYVALUE) then
       rr_ = 0._r8
    else
       rr_ = mr_ / pr_
    end if
    return
  end function GRRR

!-----------------------------------------------------------------------

  function GRHR(mr_, rwidth_, rwidth0_, rdepth_) result(hr_)
  ! Function for estimating maximum water depth assuming rectangular channel and tropezoidal flood plain
  ! here assuming the channel cross-section consists of three parts, from bottom to up,
  ! part 1 is a rectangular with bankfull depth (rdep) and bankfull width (rwid)
  ! part 2 is a tropezoidal, bottom width rwid and top width rwid0, height 0.1*((rwid0-rwid)/2), assuming slope is 0.1
  ! part 3 is a rectagular with the width rwid0
    implicit none
    real(r8), intent(in) :: mr_, rwidth_, rwidth0_, rdepth_ ! wetted channel area, channel width, flood plain wid, water depth
    real(r8)             :: hr_                             ! water depth
    
    real(r8) :: SLOPE1  ! slope of flood plain, TO DO
    real(r8) :: deltamr_

    SLOPE1 = SLOPE1def
    if(mr_ <= TINYVALUE) then
       hr_ = 0._r8
    else
       if(mr_ - rdepth_*rwidth_ <= TINYVALUE) then ! not flooded
          hr_ = mr_/rwidth_
       else ! if flooded, the find out the equivalent depth
          if(mr_ > rdepth_*rwidth_ + (rwidth_ + rwidth0_)*SLOPE1*((rwidth0_-rwidth_)/2._r8)/2._r8 + TINYVALUE) then
             deltamr_ = mr_ - rdepth_*rwidth_ - (rwidth_ + rwidth0_)*SLOPE1*((rwidth0_ - rwidth_)/2._r8)/2._r8;
             hr_ = rdepth_ + SLOPE1*((rwidth0_ - rwidth_)/2._r8) + deltamr_/(rwidth0_);
          else
             deltamr_ = mr_ - rdepth_*rwidth_;
!           !hr_ = rdepth_ + (-rwidth_+sqrt( rwidth_**2._r8  +4._r8*deltamr_/SLOPE1))*SLOPE1/2._r8
             hr_ = rdepth_ + (-rwidth_+sqrt((rwidth_*rwidth_)+4._r8*deltamr_/SLOPE1))*SLOPE1/2._r8
          end if
       end if
    end if
    return
  end function GRHR
  
!-----------------------------------------------------------------------

  function GRPR(hr_, rwidth_, rwidth0_,rdepth_) result(pr_)
  ! Function for estimating maximum water depth assuming rectangular channel and tropezoidal flood plain
  ! here assuming the channel cross-section consists of three parts, from bottom to up,
  ! part 1 is a rectangular with bankfull depth (rdep) and bankfull width (rwid)
  ! part 2 is a tropezoidal, bottom width rwid and top width rwid0, height 0.1*((rwid0-rwid)/2), assuming slope is 0.1
  ! part 3 is a rectagular with the width rwid0
    implicit none
    real(r8), intent(in) :: hr_, rwidth_, rwidth0_, rdepth_ ! wwater depth, channel width, flood plain wid, water depth
    real(r8)             :: pr_                             ! water depth
    
    real(r8) :: SLOPE1  ! slope of flood plain, TO DO
    real(r8) :: deltahr_
    logical, save :: first_call = .true.

    SLOPE1 = SLOPE1def
    if (first_call) then
       sinatanSLOPE1defr = 1.0_r8/(sin(atan(SLOPE1def)))
    endif
    first_call = .false.

    if(hr_ < TINYVALUE) then
       pr_ = 0._r8
    else
       if(hr_ <= rdepth_ + TINYVALUE) then ! not flooded
          pr_ = rwidth_ + 2._r8*hr_
       else
          if(hr_ > rdepth_ + ((rwidth0_-rwidth_)/2._r8)*SLOPE1 + TINYVALUE) then
             deltahr_ = hr_ - rdepth_ - ((rwidth0_-rwidth_)/2._r8)*SLOPE1
!           !pr_ = rwidth_ + 2._r8*(rdepth_ + ((rwidth0_-rwidth_)/2._r8)*SLOPE1/sin(atan(SLOPE1)) + deltahr_)
             pr_ = rwidth_ + 2._r8*(rdepth_ + ((rwidth0_-rwidth_)/2._r8)*SLOPE1*sinatanSLOPE1defr + deltahr_)
          else
!           !pr_ = rwidth_ + 2._r8*(rdepth_ + (hr_ - rdepth_)/sin(atan(SLOPE1)))
             pr_ = rwidth_ + 2._r8*(rdepth_ + (hr_ - rdepth_)*sinatanSLOPE1defr)
          end if
       end if
    end if
    return
  end function GRPR 
  
!-----------------------------------------------------------------------

  subroutine createFile(nio, fname)
  ! !DESCRIPTION: create a new file. if a file with the same name exists, delete it then create a new one
    implicit none
    character(len=*), intent(in) :: fname ! file name
      integer, intent(in) :: nio            !unit of the file to create
    
    integer :: ios
    logical :: filefound
    character(len=1000) :: cmd
    inquire (file=fname, exist=filefound)
    if(filefound) then
       !cmd = 'rm '//trim(fname)
       !call system(cmd)
       open (unit=nio, file=fname, status="replace", action="write", iostat=ios)
    else
       open (unit=nio, file=fname, status="new", action="write", iostat=ios)
    end if
    if(ios /= 0) then
       call shr_sys_abort( "mosart: cannot create file: "//trim(fname) )
    end if
  end subroutine createFile
  
!-----------------------------------------------------------------------

  subroutine printTest(nio)
  ! !DESCRIPTION: output the simulation results into external files
    implicit none
    integer, intent(in) :: nio        ! unit of the file to print
    
    integer :: IDlist(1:5) = (/151,537,687,315,2080/)
    integer :: ios,ii                    ! flag of io status
            

    write(unit=nio,fmt="(15(e20.11))") TRunoff%etin(IDlist(1),1)/TUnit%area(IDlist(1)), &
      TRunoff%erlateral(IDlist(1),1)/TUnit%area(IDlist(1)), TRunoff%flow(IDlist(1),1), &
      TRunoff%etin(IDlist(2),1)/TUnit%area(IDlist(2)), TRunoff%erlateral(IDlist(2),1)/TUnit%area(IDlist(2)), &
      TRunoff%flow(IDlist(2),1), &
      TRunoff%etin(IDlist(3),1)/TUnit%area(IDlist(3)), TRunoff%erlateral(IDlist(3),1)/TUnit%area(IDlist(3)), &
      TRunoff%flow(IDlist(3),1), &
      TRunoff%etin(IDlist(4),1)/TUnit%area(IDlist(4)), TRunoff%erlateral(IDlist(4),1)/TUnit%area(IDlist(4)), &
      TRunoff%flow(IDlist(4),1), &
      TRunoff%etin(IDlist(5),1)/TUnit%area(IDlist(5)), TRunoff%erlateral(IDlist(5),1)/TUnit%area(IDlist(5)), &
      TRunoff%flow(IDlist(5),1)
    !write(unit=nio,fmt="((a10),(e20.11))") theTime, liqWater%flow(ii)
    !write(unit=nio,fmt="((a10),6(e20.11))") theTime, liqWater%qsur(ii), liqWater%qsub(ii), liqWater%etin(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%erlateral(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%erin(ii), liqWater%flow(ii)
    !if(liqWater%yr(ii) > 0._r8) then
    !    write(unit=nio,fmt="((a10),6(e20.11))") theTime, liqWater%mr(ii)/liqWater%yr(ii),liqWater%yr(ii), liqWater%vr(ii), liqWater%erin(ii), liqWater%erout(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%flow(ii)
      !else
    !    write(unit=nio,fmt="((a10),6(e20.11))") theTime, liqWater%mr(ii)-liqWater%mr(ii),liqWater%yr(ii), liqWater%vr(ii), liqWater%erin(ii), liqWater%erout(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%flow(ii)
    !end if
    !write(unit=nio,fmt="((a10),7(e20.11))") theTime, liqWater%erlateral(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%wr(ii),liqWater%mr(ii), liqWater%yr(ii), liqWater%pr(ii), liqWater%rr(ii), liqWater%flow(ii)
    !write(unit=nio,fmt="((a10),7(e20.11))") theTime, liqWater%yh(ii), liqWater%dwh(ii),liqWater%etin(ii), liqWater%vr(ii), liqWater%erin(ii), liqWater%erout(ii)/(TUnit%area(ii)*TUnit%frac(ii)), liqWater%flow(ii)
  
  end subroutine printTest

!-----------------------------------------------------------------------

end MODULE MOSART_physics_mod

