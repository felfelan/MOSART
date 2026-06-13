module RtmHistFlds

!-----------------------------------------------------------------------
! !DESCRIPTION:
! Module containing initialization of RTM history fields and files
! This is the module that the user must modify in order to add new
! history fields or modify defaults associated with existing history
! fields.
!
! !USES:
  use shr_kind_mod   , only: r8 => shr_kind_r8
  use RunoffMod      , only : rtmCTL, TRunoff
  use RtmHistFile    , only : RtmHistAddfld, RtmHistPrintflds
  use rof_cpl_indices, only : nt_rtm, rtm_tracers  

  implicit none
!
! !PUBLIC MEMBER FUNCTIONS:
  public :: RtmHistFldsInit 
  public :: RtmHistFldsSet
!
!------------------------------------------------------------------------

contains

!-----------------------------------------------------------------------

  subroutine RtmHistFldsInit()

    !-------------------------------------------------------
    ! DESCRIPTION:
    ! Build master field list of all possible fields in a history file.
    ! Each field has associated with it a ``long\_name'' netcdf attribute that
    ! describes what the field is, and a ``units'' attribute. A subroutine is
    ! called to add each field to the masterlist.
    !
    ! ARGUMENTS:
    implicit none
    !-------------------------------------------------------

    call RtmHistAddfld (fname='RIVER_DISCHARGE_OVER_LAND'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART river basin flow: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%runofflnd_nt1, default='active')

    call RtmHistAddfld (fname='RIVER_DISCHARGE_OVER_LAND'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART river basin flow: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%runofflnd_nt2, default='active')

    call RtmHistAddfld (fname='NO3_Instability_Ratio', units='-',  &
         avgflag='A', long_name='NO3 Instability Ratio', &
         ptr_rof=rtmCTL%nInstableRatio, default='active')

    call RtmHistAddfld (fname='NO3_Concentration_Rate', units='gN/s',  &
         avgflag='A', long_name='NO3 Discharge Rate', &
         ptr_rof=rtmCTL%no3_DisLand, default='active')

    call RtmHistAddfld (fname='SMIN_NO3_RUNOFF_FROM_COUPLER', units='gN/s',  &
         avgflag='A', long_name='Amount of mineral runoff NO3 from lnd (total flux received from coupler)', &
         ptr_rof=rtmCTL%no3_runoff, default='active')

    call RtmHistAddfld (fname='SMIN_NO3_LEACHED_FROM_COUPLER', units='gN/s',  &
         avgflag='A', long_name='Amount of mineral leached NO3 from lnd (total flux received from coupler)', &
         ptr_rof=rtmCTL%no3_leached, default='active')

    call RtmHistAddfld (fname='RIVER_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART river discharge into ocean: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%runoffocn_nt1, default='inactive')

    call RtmHistAddfld (fname='RIVER_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART river discharge into ocean: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%runoffocn_nt2, default='inactive')

    call RtmHistAddfld (fname='TOTAL_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(1)), units='m3/s', &
         avgflag='A', long_name='MOSART total discharge into ocean: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%runofftot_nt1, default='active')

    call RtmHistAddfld (fname='TOTAL_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(2)), units='m3/s', &
         avgflag='A', long_name='MOSART total discharge into ocean: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%runofftot_nt2, default='active')

    call RtmHistAddfld (fname='TOTAL_NO3_DISCHARGE_TO_OCEAN', units='gN/s', &
         avgflag='A', long_name='MOSART total NO3 discharge into ocean', &
         ptr_rof=rtmCTL%no3_Distot, default='active')

    call RtmHistAddfld (fname='DIRECT_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(1)), units='m3/s', &
         avgflag='A', long_name='MOSART direct discharge into ocean: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%runoffdir_nt1, default='active')

    call RtmHistAddfld (fname='DIRECT_DISCHARGE_TO_OCEAN'//'_'//trim(rtm_tracers(2)), units='m3/s', &
         avgflag='A', long_name='MOSART direct discharge into ocean: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%runoffdir_nt2, default='active')

    call RtmHistAddfld (fname='DIRECT_NO3_DISCHARGE_TO_OCEAN', units='gN/s', &
         avgflag='A', long_name='MOSART direct NO3 discharge into ocean', &
         ptr_rof=rtmCTL%directno3, default='active')

    call RtmHistAddfld (fname='STORAGE'//'_'//trim(rtm_tracers(1)), units='m3',  &
         avgflag='A', long_name='MOSART storage: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%volr_nt1, default='inactive')

    call RtmHistAddfld (fname='STORAGE'//'_'//trim(rtm_tracers(2)), units='m3',  &
         avgflag='A', long_name='MOSART storage: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%volr_nt2, default='inactive')

    call RtmHistAddfld (fname='STORAGE_MCH', units='m3',  &
         avgflag='A', long_name='MOSART main channelstorage', &
         ptr_rof=rtmCTL%volr_mch, default='active')

    call RtmHistAddfld (fname='NO3_STORAGE_MCH', units='gN',  &
         avgflag='A', long_name='MOSART main channel NO3 storage', &
         ptr_rof=rtmCTL%no3r, default='active')

    call RtmHistAddfld (fname='NO3_Hillslope', units='gN/m2',  &
         avgflag='A', long_name='MOSART Hillslope NO3 storage', &
         ptr_rof=rtmCTL%no3h, default='active')

    call RtmHistAddfld (fname='NO3_SubN', units='gN',  &
         avgflag='A', long_name='MOSART sub-network NO3 storage', &
         ptr_rof=rtmCTL%no3t, default='active')

    call RtmHistAddfld (fname='NO3_etoutno3', units='gN/s',  &
         avgflag='A', long_name='MOSART Flow Out of the Sub-network', &
         ptr_rof=TRunoff%etoutno3, default='active')

    call RtmHistAddfld (fname='NO3_etinno3', units='gN/s',  &
         avgflag='A', long_name='MOSART Flow In of the Sub-network', &
         ptr_rof=TRunoff%etinno3, default='active')

    call RtmHistAddfld (fname='NO3_STORAGE', units='gN',  &
         avgflag='A', long_name='MOSART NO3 storage', &
         ptr_rof=rtmCTL%volno3, default='active')

    call RtmHistAddfld (fname='DVOLRDT_LND'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART land change in storage: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%dvolrdtlnd_nt1, default='inactive')

    call RtmHistAddfld (fname='DVOLRDT_LND'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART land change in storage: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%dvolrdtlnd_nt2, default='inactive')

    call RtmHistAddfld (fname='DVOLRDT_OCN'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART ocean change of storage: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%dvolrdtocn_nt1, default='inactive')

    call RtmHistAddfld (fname='DVOLRDT_OCN'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART ocean change of storage: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%dvolrdtocn_nt2, default='inactive')

    call RtmHistAddfld (fname='QSUR'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART input surface runoff: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%qsur_nt1, default='active')

    call RtmHistAddfld (fname='QSUR'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART input surface runoff: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%qsur_nt2, default='inactive')

    call RtmHistAddfld (fname='QSUB'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART input subsurface runoff: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%qsub_nt1, default='active')

    call RtmHistAddfld (fname='QSUB'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART input subsurface runoff: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%qsub_nt2, default='inactive')

    call RtmHistAddfld (fname='QGWL'//'_'//trim(rtm_tracers(1)), units='m3/s',  &
         avgflag='A', long_name='MOSART input GWL runoff: '//trim(rtm_tracers(1)), &
         ptr_rof=rtmCTL%qgwl_nt1, default='inactive')

    call RtmHistAddfld (fname='QGWL'//'_'//trim(rtm_tracers(2)), units='m3/s',  &
         avgflag='A', long_name='MOSART input GWL runoff: '//trim(rtm_tracers(2)), &
         ptr_rof=rtmCTL%qgwl_nt2, default='inactive')

    call RtmHistAddfld (fname='QIRRIG_FROM_COUPLER', units='m3/s',  &
         avgflag='A', long_name='Amount of water used for irrigation (total flux received from coupler)', &
         ptr_rof=rtmCTL%qirrig, default='active')

    call RtmHistAddfld (fname='QIRRIG_ACTUAL', units='m3/s',  &
         avgflag='A', long_name='Actual irrigation (if limited by river storage)', &
         ptr_rof=rtmCTL%qirrig_actual, default='active')

    ! Print masterlist of history fields

    call RtmHistPrintflds()

  end subroutine RtmHistFldsInit

!-----------------------------------------------------------------------

  subroutine RtmHistFldsSet()

    !-----------------------------------------------------------------------
    ! !DESCRIPTION:
    ! Set mosart history fields as 1d poitner arrays
    !
    implicit none
	
    integer  :: iunit
    !-----------------------------------------------------------------------

    ! Currently only have two tracers

    rtmCTL%runofflnd_nt1(:)  = rtmCTL%runofflnd(:,1)
    rtmCTL%runofflnd_nt2(:)  = rtmCTL%runofflnd(:,2)

    rtmCTL%runoffocn_nt1(:)  = rtmCTL%runoffocn(:,1)
    rtmCTL%runoffocn_nt2(:)  = rtmCTL%runoffocn(:,2)

    rtmCTL%runofftot_nt1(:)  = rtmCTL%runofftot(:,1)
    rtmCTL%runofftot_nt2(:)  = rtmCTL%runofftot(:,2)

    rtmCTL%runoffdir_nt1(:)  = rtmCTL%direct(:,1)
    rtmCTL%runoffdir_nt2(:)  = rtmCTL%direct(:,2)

    rtmCTL%dvolrdtlnd_nt1(:) = rtmCTL%dvolrdtlnd(:,1)
    rtmCTL%dvolrdtlnd_nt2(:) = rtmCTL%dvolrdtlnd(:,2)

    rtmCTL%dvolrdtocn_nt1(:) = rtmCTL%dvolrdtocn(:,1)
    rtmCTL%dvolrdtocn_nt2(:) = rtmCTL%dvolrdtocn(:,2)

    rtmCTL%volr_nt1(:)       = rtmCTL%volr(:,1)
    rtmCTL%volr_nt2(:)       = rtmCTL%volr(:,2)
    rtmCTL%volr_mch(:)       = rtmCTL%wr(:,1)

    rtmCTL%qsub_nt1(:)       = rtmCTL%qsub(:,1)
    rtmCTL%qsub_nt2(:)       = rtmCTL%qsub(:,2)

    rtmCTL%qsur_nt1(:)       = rtmCTL%qsur(:,1)
    rtmCTL%qsur_nt2(:)       = rtmCTL%qsur(:,2)

    rtmCTL%qgwl_nt1(:)       = rtmCTL%qgwl(:,1)
    rtmCTL%qgwl_nt2(:)       = rtmCTL%qgwl(:,2)

    do iunit=rtmCTL%begr,rtmCTL%endr
      if (rtmCTL%nTstep(iunit) /= 0._r8) rtmCTL%nInstableRatio(iunit) = dble(rtmCTL%nInstable(iunit)/rtmCTL%nTstep(iunit))
      if (rtmCTL%volr_mch(iunit) /= 0._r8 .and. rtmCTL%mask(iunit)==1) then 
          rtmCTL%no3_conc(iunit)  = rtmCTL%no3_DisLand(iunit)/rtmCTL%volr_mch(iunit)
          rtmCTL%no3r_conc(iunit) = rtmCTL%no3r(iunit)/rtmCTL%volr_mch(iunit)
      endif
    end do

  end subroutine RtmHistFldsSet


end module RtmHistFlds
