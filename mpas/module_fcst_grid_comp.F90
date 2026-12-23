#define ESMF_ERR_ABORT(rc) \
if (rc /= ESMF_SUCCESS) write(0,*) 'rc=',rc,__FILE__,__LINE__; if(ESMF_LogFoundError(rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) call ESMF_Finalize(endflag=ESMF_END_ABORT)
! ###########################################################################################
!> \file module_fcst_grid_comp.F90
!>
!> ESMF forecast gridded component for MPAS ATMosphere.
!>
! ###########################################################################################
module module_fcst_grid_comp
  use mpi_f08
  use esmf
  use nuopc
  use atmos_model_mod,    only: dycore_only
  use atmos_model_mod,    only: atmos_model_init, atmos_model_end, atmos_control_type
  use atmos_model_mod,    only: atmos_model_radiation_physics, atmos_model_dynamics,        &
                                atmos_model_microphysics, update_atmos_model_state,         &
                                atmos_model_output
  use module_mpas_config, only: dt_atmos, fcst_mpi_comm, fcst_ntasks, calendar,             &
                                pio_subsystem_lbc, pio_subsystem_output, pio_subsystem_oro, &
                                pio_subsystem_ic, pio_stride, pio_numiotasks,               &
                                pio_rearranger, pio_root
  use CCPP_data,          only: GFS_control
  use mpas_log,           only: mpas_log_write
  use mpas_derived_types, only: MPAS_LOG_CRIT, mpas_pool_type
  use mpas_pool_routines, only: mpas_pool_get_subpool, mpas_pool_get_array
  use ufs_mpas_io,        only: domain_ptr
  use module_mpas_config, only: nCellsSolve, nCellsGlobal, nVertLevels, mesh_atm
  use module_cplfields,   only: importFieldsInfo, exportFieldsInfo, importFields, exportFields, &
                                realizeConnectedCplFields
  use module_cplscalars,  only: flds_scalar_name, flds_scalar_num, flds_scalar_index_nx, &
                                flds_scalar_index_ny, flds_scalar_index_ntile, State_SetScalar

  implicit none
  private

  !---- model defined-types ----
  type(atmos_control_type), save :: Atmos
  integer                        :: n_atmsteps

  !----- coupled model data -----
  integer :: calendar_type = -99
  integer :: date_init(6)

  integer :: mype = 0
  integer, parameter :: THIRTY_DAY_MONTHS = 1,      JULIAN = 2, &
                        GREGORIAN = 3,              NOLEAP = 4, &
                        NO_CALENDAR = 0,  INVALID_CALENDAR =-1

  
  public SetServices

contains

  ! #########################################################################################
  ! ESMF entrypoints for forecast grid-component.
  ! #########################################################################################
  subroutine SetServices(fcst_comp, rc)
    type(ESMF_GridComp)  :: fcst_comp
    integer, intent(out) :: rc

    rc = ESMF_SUCCESS

    ! Initialize
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_INITIALIZE, &
                                    userRoutine=fcst_initialize, phase=1, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Advertise
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_INITIALIZE, &
                                    userRoutine=fcst_advertise, phase=2, rc=rc)

    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Realize
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_INITIALIZE, &
                                    userRoutine=fcst_realize, phase=3, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Run Phase 1
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_RUN, &
                                    userRoutine=fcst_run_phase_1, phase=1, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Run Phase 2
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_RUN, &
                                    userRoutine=fcst_run_phase_2, phase=2, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Finalize
    call ESMF_GridCompSetEntryPoint(fcst_comp, ESMF_METHOD_FINALIZE, &
                                    userRoutine=fcst_finalize, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    
  end subroutine SetServices
  
  ! #########################################################################################
  ! Initialize the ESMF forecast grid component.
  ! #########################################################################################
  subroutine fcst_initialize(fcst_comp, importState, exportState, clock, rc)
    use pio, only: pio_init
    type(esmf_GridComp)                    :: fcst_comp
    type(ESMF_State)                       :: importState, exportState
    type(esmf_Clock)                       :: clock
    integer,intent(out)                    :: rc

    ! Locals
    type(ESMF_VM) :: VM
    type(ESMF_Time) :: CurrTime, StartTime, StopTime
    type(ESMF_Config) :: cf
    real(kind=8) :: tbeg1
    logical :: fexist
    integer :: io_unit, calendar_type_res, date_res(6), date_init_res(6)
    integer,dimension(6) :: date, date_end

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS
    
    ! Timing info (debug mode)
    tbeg1 = mpi_wtime()

    !
    ! Forecast-component VM: rank and communicator of the forecast tasks only.
    ! (With quilting, the parent atmosphere communicator also contains the write
    !  tasks, which never enter this routine, so PIO must not be initialized on it.)
    !
    call ESMF_VMGetCurrent(vm=vm,rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    call ESMF_VMGet(vm=vm, localPet=mype, mpiCommunicator=fcst_mpi_comm%mpi_val, &
                    petCount=fcst_ntasks, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    if (mype == 0) write(*,*)'in fcst_initialize, fcst_ntasks=',fcst_ntasks

    !
    ! The cap validated the PIO layout against the full atmosphere PET count;
    ! re-validate it against the forecast tasks before initializing PIO.
    !
    call fcst_check_pio_layout(fcst_ntasks)
    if (mype == 0) write(*,'(A,4I6)') 'in fcst_initialize, PIO root/stride/numiotasks/rearranger = ', &
         pio_root, pio_stride, pio_numiotasks, pio_rearranger

    !
    ! Initialize PIO
    !
    allocate(pio_subsystem_ic)
    call pio_init(mype, fcst_mpi_comm%mpi_val, pio_numiotasks, 0, pio_stride, pio_rearranger, pio_subsystem_ic, base=pio_root)
    allocate(pio_subsystem_oro)
    call pio_init(mype, fcst_mpi_comm%mpi_val, pio_numiotasks, 0, pio_stride, pio_rearranger, pio_subsystem_oro, base=pio_root)
    allocate(pio_subsystem_lbc)
    call pio_init(mype, fcst_mpi_comm%mpi_val, pio_numiotasks, 0, pio_stride, pio_rearranger, pio_subsystem_lbc, base=pio_root)
    allocate(pio_subsystem_output)
    call pio_init(mype, fcst_mpi_comm%mpi_val, pio_numiotasks, 0, pio_stride, pio_rearranger, pio_subsystem_output, base=pio_root)
    
    CF = ESMF_ConfigCreate(rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Load resoure file.
    call ESMF_ConfigLoadFile(config=CF ,filename='model_configure' ,rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    select case( ESMF_UtilStringUpperCase(trim(calendar)) )
    case( 'JULIAN' )
        calendar_type = JULIAN
    case( 'GREGORIAN' )
        calendar_type = GREGORIAN
    case( 'NOLEAP' )
        calendar_type = NOLEAP
    case( 'THIRTY_DAY' )
        calendar_type = THIRTY_DAY_MONTHS
    case( 'NO_CALENDAR' )
        calendar_type = NO_CALENDAR
    case default
        call mpas_log_write( 'fcst_initialize: calendar must be one of '// &
                             'JULIAN|GREGORIAN|NOLEAP|THIRTY_DAY|NO_CALENDAR.',&
                             messageType=MPAS_LOG_CRIT)
    end select

    !call set_calendar_type (calendar_type)

    !
    ! Set atmos time.
    !
    call ESMF_ClockGet(clock, CurrTime=CurrTime, StartTime=StartTime, &
                       StopTime=StopTime, rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    date_init = 0
    call ESMF_TimeGet (StartTime,                      &
                       YY=date_init(1), MM=date_init(2), DD=date_init(3), &
                       H=date_init(4),  M =date_init(5), S =date_init(6), rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    if (mype == 0) write(*,'(A,6I5)') 'in fcst_initialize, StartTime=',date_init

    date=0
    call ESMF_TimeGet (CurrTime,                           &
                       YY=date(1), MM=date(2), DD=date(3), &
                       H=date(4),  M =date(5), S =date(6), rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    if (mype == 0) write(*,'(A,6I5)') 'in fcst_initialize, CurrTime =',date

    date_end=0
    call ESMF_TimeGet (StopTime,                                       &
                       YY=date_end(1), MM=date_end(2), DD=date_end(3), &
                       H=date_end(4),  M =date_end(5), S =date_end(6), rc=rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    if (mype == 0) write(*,'(A,6I5)') 'in fcst_initialize, StopTime =',date_end

    !
    ! If this is a restarted run ('INPUT/coupler.res' file exists, compare date and date_init
    ! to the values in 'coupler.res'.
    !
    if (mype == 0) then
       inquire(FILE='INPUT/coupler.res', EXIST=fexist)
       if (fexist) then  ! file exists, this is a restart run

          open(newunit=io_unit, file='INPUT/coupler.res', status='old', action='read', err=998)
          read (io_unit,*,err=999) calendar_type_res
          read (io_unit,*) date_init_res
          read (io_unit,*) date_res
          close(io_unit)

          if(date_res(1) == 0 .and. date_init_res(1) /= 0) date_res = date_init_res

          if(mype == 0) write(*,'(A,6(I4))') 'in fcst_initialize, INPUT/coupler.res: date_init=',date_init_res
          if(mype == 0) write(*,'(A,6(I4))') 'in fcst_initialize, INPUT/coupler.res: date     =',date_res

          if (calendar_type /= calendar_type_res) then
             write(0,'(A)')      'fcst_initialize ERROR: calendar_type /= calendar_type_res'
             write(0,'(A,6(I4))')'                       calendar_type     = ', calendar_type
             write(0,'(A,6(I4))')'                       calendar_type_res = ', calendar_type_res
             call ESMF_Finalize(endflag=ESMF_END_ABORT)
          endif

          if (.not. ALL(date_init.EQ.date_init_res)) then
             write(0,'(A)')      'fcst_initialize ERROR: date_init /= date_init_res'
             write(0,'(A,6(I4))')'                       date_init     = ', date_init
             write(0,'(A,6(I4))')'                       date_init_res = ', date_init_res
             call ESMF_Finalize(endflag=ESMF_END_ABORT)
          endif

          if (.not. ALL(date.EQ.date_res)) then
             write(0,'(A)')      'fcst_initialize ERROR: date /= date_res'
             write(0,'(A,6(I4))')'                       date     = ', date
             write(0,'(A,6(I4))')'                       date_res = ', date_res
             call ESMF_Finalize(endflag=ESMF_END_ABORT)
          endif

999       continue
998       continue

       endif ! fexist
    endif ! mype == 0

    if (mype == 0) write(*,*)'fcst_initialize, time_init=', date_init,'time=',date,'time_end=',date_end,'dt_atmos=',dt_atmos

    ! #######################################################################################
    ! Initialize component models.
    ! atmos_model_init() calls the MPAS dycore initialization.
    ! #######################################################################################
    call atmos_model_init(Atmos, fcst_mpi_comm, calendar, CurrTime, StartTime, StopTime)

    ! Timing info (debug mode)
    if (mype == 0) write(*,*)'PASS(fcst_initialize): Time is ', mpi_wtime() - tbeg1
   
  end subroutine fcst_initialize

  ! ###########################################################################################
  ! Advertise the ESMF forecast grid component.
  ! ###########################################################################################
  subroutine fcst_advertise(fcst_comp, importState, exportState, clock, rc)
    type(esmf_GridComp) :: fcst_comp
    type(ESMF_State)    :: importState, exportState
    type(esmf_Clock)    :: clock
    integer,intent(out) :: rc

    integer :: i

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS

    do i = 1, size(importFieldsInfo)
      call NUOPC_Advertise(importState, StandardName=trim(importFieldsInfo(i)%name), &
                           SharePolicyField='share', rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    end do

    do i = 1, size(exportFieldsInfo)
      call NUOPC_Advertise(exportState, StandardName=trim(exportFieldsInfo(i)%name), &
                           SharePolicyField='share', rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    end do

  end subroutine fcst_advertise
  
  ! ###########################################################################################
  ! Realize the ESMF forecast grid component.
  ! ###########################################################################################
  subroutine fcst_realize(fcst_comp, importState, exportState, clock, rc)
    type(esmf_GridComp) :: fcst_comp
    type(ESMF_State)    :: importState, exportState
    type(esmf_Clock)    :: clock
    integer,intent(out) :: rc

    ! Locals
    type(ESMF_DistGrid)     :: distGrid
    type(ESMF_Mesh), target :: mesh
    type(ESMF_Mesh), pointer :: meshp
    type(mpas_pool_type), pointer :: meshPool
    integer, pointer        :: indexToCellID(:)

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS

    ! ESMF mesh for MPAS cells (coupled runs only, mesh_atm from ufs.configure)
    meshp => null()
    if (len_trim(mesh_atm) > 0) then
      ! Mesh with owned cells (same order as physics columns)
      call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', meshPool)
      call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
      distGrid = ESMF_DistGridCreate(arbSeqIndexList=indexToCellID(1:nCellsSolve), rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      mesh = ESMF_MeshCreate(filename=trim(mesh_atm), fileformat=ESMF_FILEFORMAT_ESMFMESH, &
                             elementDistgrid=distGrid, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      meshp => mesh
    end if

    call realizeConnectedCplFields(exportState, numLevels=nVertLevels, numSoilLayers=GFS_control%lsoil, &
         numTracers=0, fields_info=exportFieldsInfo, state_tag='MPAS Export', fieldList=exportFields, &
         fill_value=0.0_ESMF_KIND_R8, rc=rc, mesh=meshp)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    if (flds_scalar_num > 0) then
      call State_SetScalar(real(nCellsGlobal,ESMF_KIND_R8), flds_scalar_index_nx, exportState, &
                           flds_scalar_name, flds_scalar_num, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      call State_SetScalar(1.0_ESMF_KIND_R8, flds_scalar_index_ny, exportState, &
                           flds_scalar_name, flds_scalar_num, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      call State_SetScalar(1.0_ESMF_KIND_R8, flds_scalar_index_ntile, exportState, &
                           flds_scalar_name, flds_scalar_num, rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
    end if

    call realizeConnectedCplFields(importState, numLevels=nVertLevels, numSoilLayers=GFS_control%lsoil, &
         numTracers=0, fields_info=importFieldsInfo, state_tag='MPAS Import', fieldList=importFields, &
         fill_value=9.99e20_ESMF_KIND_R8, rc=rc, mesh=meshp)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

  end subroutine fcst_realize
  
  ! ###########################################################################################
  ! Run phase(1) for the ESMF forecast grid component.
  ! ###########################################################################################
  subroutine fcst_run_phase_1(fcst_comp, importState, exportState, clock, rc)
    type(ESMF_GridComp) :: fcst_comp
    type(ESMF_State)    :: importState, exportState
    type(ESMF_Clock)    :: clock
    integer,intent(out) :: rc

    ! Locals
    integer             :: seconds
    real(kind=8)        :: mpi_wtime, tbeg1
    logical,save        :: first=.true.
    integer,save        :: dt_cap=0
    type(ESMF_Time)     :: currTime,stopTime,startTIme
    
    ! Timing info.
    tbeg1 = mpi_wtime()

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS

    call ESMF_ClockGet(clock, currTime=currTime, startTime=startTime, rc=rc)
    call ESMF_TimeIntervalGet(currTime-StartTime, s=seconds, rc=rc)
    n_atmsteps = seconds/dt_atmos

    if (first) then
       call ESMF_ClockGet(clock, currTime=currTime, stopTime=stopTime, rc=rc)
       if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

       call ESMF_TimeIntervalGet(stopTime-currTime, s=dt_cap, rc=rc)
       if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

       first=.false.
    endif
    
    if ( dt_cap > 0 .and. mod(seconds, dt_cap) == 0 ) then
       Atmos%isAtCapTime = .true.
    else
       Atmos%isAtCapTime = .false.
    endif

    call fcst_import(rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Call forecast integration subroutines...
    if (dycore_only) then
       call atmos_model_dynamics (Atmos)
    else
       call atmos_model_radiation_physics (Atmos)
       call atmos_model_dynamics (Atmos)
       call atmos_model_microphysics (Atmos)
    endif
    call atmos_model_output (Atmos)

    call fcst_export(rc)
    if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

    ! Timing info (debug mode)
    if (mype == 0) write(*,'(A,I16,A,F16.6)')'PASS(fcstRUN phase 1), n_atmsteps = ', &
                                               n_atmsteps,' time is ',mpi_wtime()-tbeg1
  end subroutine fcst_run_phase_1

  ! ###########################################################################################
  ! Fill connected export fields from CCPP physics data (fluxes positive downward,
  ! SW bands as in FV3 setup_exportdata, requires cplflx=.true.).
  ! ###########################################################################################
  subroutine fcst_export(rc)
    use CCPP_data, only: statein => GFS_statein, surface => GFS_sfcprop, &
                         radiation => GFS_radtend, diag => GFS_intdiag, &
                         coupling => GFS_coupling
    integer, intent(out) :: rc

    integer :: n, i
    character(len=ESMF_MAXSTR)  :: fieldName
    real(ESMF_KIND_R8), pointer :: fptr(:)
    real(ESMF_KIND_R8)          :: rho(nCellsSolve)
    real(ESMF_KIND_R8), parameter :: cp = 1004.5d0, rd = 287.05d0, rv = 461.5d0

    rc = ESMF_SUCCESS

    do i = 1, nCellsSolve
      rho(i) = statein%prsl(i,1) / (rd * statein%tgrs(i,1) * &
               (1.d0 + (rv/rd - 1.d0) * statein%qgrs(i,1,GFS_control%ntqv)))
    end do

    do n = 1, size(exportFields)
      if (.not. ESMF_FieldIsCreated(exportFields(n))) cycle
      call ESMF_FieldGet(exportFields(n), name=fieldName, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      if (trim(fieldName) == trim(flds_scalar_name)) cycle
      call ESMF_FieldGet(exportFields(n), farrayPtr=fptr, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

      select case (trim(fieldName))
      case ('inst_pres_height_surface')   ! Sa_pslv
        fptr(:) = statein%pgr(1:nCellsSolve)
      case ('inst_zonal_moment_flx')      ! Faxa_taux
        fptr(:) = -diag%dusfci(1:nCellsSolve)
      case ('inst_merid_moment_flx')      ! Faxa_tauy
        fptr(:) = -diag%dvsfci(1:nCellsSolve)
      case ('inst_sensi_heat_flx')        ! Faxa_sen
        fptr(:) = -rho(:) * cp * surface%hflx(1:nCellsSolve)
      case ('inst_evap_rate')             ! Faxa_evap
        fptr(:) = -rho(:) * surface%evap(1:nCellsSolve)
      case ('inst_net_lw_flx')            ! Faxa_lwnet
        fptr(:) = radiation%sfcflw(1:nCellsSolve)%dnfxc - radiation%sfcflw(1:nCellsSolve)%upfxc
      case ('inst_prec_rate')             ! Faxa_rain
        fptr(:) = diag%rain(1:nCellsSolve) * GFS_control%rho_h2o / GFS_control%dtp
      case ('inst_down_sw_ir_dir_flx')    ! Faxa_swndr
        fptr(:) = coupling%dnirbmi_cpl(1:nCellsSolve)
      case ('inst_down_sw_ir_dif_flx')    ! Faxa_swndf
        fptr(:) = coupling%dnirdfi_cpl(1:nCellsSolve)
      case ('inst_down_sw_vis_dir_flx')   ! Faxa_swvdr
        fptr(:) = coupling%dvisbmi_cpl(1:nCellsSolve)
      case ('inst_down_sw_vis_dif_flx')   ! Faxa_swvdf
        fptr(:) = coupling%dvisdfi_cpl(1:nCellsSolve)
      end select
    end do

  end subroutine fcst_export

  ! ###########################################################################################
  ! Ingest connected import fields into CCPP physics data (SST as in FV3 assign_importdata).
  ! ###########################################################################################
  subroutine fcst_import(rc)
    use CCPP_data, only: surface => GFS_sfcprop
    integer, intent(out) :: rc

    integer :: n, i
    character(len=ESMF_MAXSTR)  :: fieldName
    real(ESMF_KIND_R8), pointer :: fptr(:)

    rc = ESMF_SUCCESS

    do n = 1, size(importFields)
      if (.not. ESMF_FieldIsCreated(importFields(n))) cycle
      call ESMF_FieldGet(importFields(n), name=fieldName, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
      if (trim(fieldName) == trim(flds_scalar_name)) cycle
      call ESMF_FieldGet(importFields(n), farrayPtr=fptr, rc=rc)
      if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

      select case (trim(fieldName))
      case ('sea_surface_temperature')    ! So_t
        if (GFS_control%cplocn2atm) then
          do i = 1, nCellsSolve
            if (surface%oceanfrac(i) > 0.0 .and. fptr(i) > 150.0_ESMF_KIND_R8) surface%tsfco(i) = fptr(i)
          end do
        end if
      end select
    end do

  end subroutine fcst_import

  ! ###########################################################################################
  ! Run phase(2) for the ESMF forecast grid component
  ! ###########################################################################################
  subroutine fcst_run_phase_2(fcst_comp, importState, exportState, clock, rc)
    type(ESMF_GridComp) :: fcst_comp
    type(ESMF_State)    :: importState, exportState
    type(ESMF_Clock)    :: clock
    integer,intent(out) :: rc

    real(kind=8)                           :: mpi_wtime, tbeg1
    integer                                :: FBCount, i
    logical                                :: isPresent
    character(len=esmf_maxstr),allocatable :: itemNameList(:)
    type(ESMF_StateItem_Flag), allocatable :: itemTypeList(:)
    type(ESMF_FieldBundle)                 :: fcstExportFB
    ! Timing info.
    tbeg1 = mpi_wtime()

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS

    call update_atmos_model_state(Atmos)

    ! update fhzero
    call ESMF_StateGet(exportState, itemCount=FBCount, rc=rc)

    allocate (itemNameList(FBCount))
    allocate (itemTypeList(FBCount))
    call ESMF_StateGet(exportState, &
                       itemNameList=itemNameList, &
                       itemTypeList=itemTypeList, &
                       rc=rc)
    do i=1, FBcount
       if (itemTypeList(i) == ESMF_STATEITEM_FIELDBUNDLE) then
          call ESMF_StateGet(exportState, itemName=itemNameList(i), &
                             fieldbundle=fcstExportFB, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

          call ESMF_AttributeGet(fcstExportFB, convention="NetCDF", purpose="MPAS", &
                                 name="fhzero", isPresent=isPresent, rc=rc)
          if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return

          if (isPresent) then
             call ESMF_AttributeSet(fcstExportFB, convention="NetCDF", purpose="FV3", name="fhzero", value=GFS_control%fhzero, rc=rc)
             if (ESMF_LogFoundError(rcToCheck=rc, msg=ESMF_LOGERR_PASSTHRU, line=__LINE__, file=__FILE__)) return
          endif
       else
          !***### anything but a FieldBundle in the state is unexpected here
          call ESMF_LogSetError(ESMF_RC_ARG_BAD,                                 &
                                msg="Only FieldBundles supported in fcstState.", &
                                line=__LINE__, file=__FILE__, rcToReturn=rc)
          return
       endif
    enddo
    
    if (mype == 0) write(*,'(A,I16,A,F16.6)')'PASS: fcstRUN phase 2, n_atmsteps = ', &
                                              n_atmsteps,' time is ',mpi_wtime()-tbeg1

  end subroutine fcst_run_phase_2
  ! ###########################################################################################
  ! Finalize the ESMF forecast grid component.
  ! ###########################################################################################
  subroutine fcst_finalize(fcst_comp, importState, exportState, clock, rc)
    type(esmf_GridComp) :: fcst_comp
    type(ESMF_State)    :: importState, exportState
    type(esmf_Clock)    :: clock
    integer,intent(out) :: rc

    ! Locals
    real(kind=8)        :: mpi_wtime, tbeg1

    ! Initialize ESMF error message.
    rc = ESMF_SUCCESS

     ! Timing info (debug mode)
    tbeg1 = mpi_wtime()
    
    call atmos_model_end (Atmos)

    ! Timing info (debug mode)
    if (mype == 0) write(*,*)'PASS(fcst_finalize): total is ', mpi_wtime() - tbeg1
    
  end subroutine fcst_finalize

  ! ###########################################################################################
  ! Make the PIO I/O-task layout valid for a communicator of ntasks tasks.
  ! Same rules as ufsatm_cap.F90 InitializeAdvertise, which validates against the
  ! full atmosphere PET count (forecast + write tasks).
  ! ###########################################################################################
  subroutine fcst_check_pio_layout(ntasks)
    use pio, only: PIO_IOTYPE_PNETCDF, PIO_IOTYPE_NETCDF4P
    use module_mpas_config, only: pio_iotype
    integer, intent(in) :: ntasks

    if (pio_root < 0 .or. pio_root > ntasks-1) pio_root = min(1, ntasks-1)

    ! parallel I/O requires at least two I/O tasks
    if (ntasks > 1 .and. pio_numiotasks == 1 .and. &
        (pio_iotype == PIO_IOTYPE_PNETCDF .or. pio_iotype == PIO_IOTYPE_NETCDF4P)) then
       pio_numiotasks = 2
       pio_stride     = max(1, min(pio_stride, ntasks/2))
    endif

    if (pio_root + pio_stride*(pio_numiotasks-1) >= ntasks .or. &
        pio_stride <= 0 .or. pio_numiotasks <= 0) then
       if (ntasks < 100) then
          pio_stride = max(1, ntasks/4)
       else if (ntasks < 1000) then
          pio_stride = max(1, ntasks/8)
       else
          pio_stride = max(1, ntasks/16)
       end if
       if (pio_stride > 1) then
          pio_numiotasks = ntasks/pio_stride
          pio_root       = min(1, ntasks-1)
       else
          pio_numiotasks = ntasks
          pio_root       = 0
       end if
    end if
  end subroutine fcst_check_pio_layout
end module  module_fcst_grid_comp
