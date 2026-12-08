module mo_lightning
  !----------------------------------------------------------------------
  ! ... CAM wrapper around atmos_phys schemes/lightning/lightning_nox.F90
  !----------------------------------------------------------------------

  use shr_kind_mod,      only : r8 => shr_kind_r8
  use ppgrid,            only : begchunk, endchunk, pcols, pver
  use phys_grid,         only : ngcols_p => num_global_phys_cols
  use cam_abortutils,    only : endrun
  use cam_logfile,       only : iulog
  use spmd_utils,        only : masterproc, mpicom

  use physics_buffer, only : pbuf_get_index, physics_buffer_desc, pbuf_get_field, pbuf_get_chunk
  use physics_buffer, only : pbuf_add_field, pbuf_set_field, dtype_r8

  use lightning_nox,  only : calc_nox_prod
  use lightning_nox,  only : lightning_nox_init, lightning_flash_rates
  use lightning_nox,  only : lightning_no_vertical_dist

  implicit none

  private

  public  :: lightning_readnl
  public  :: lightning_register
  public  :: lightning_init
  public  :: lightning_no_prod
  public  :: prod_no

  real(r8),protected, allocatable :: prod_no(:,:,:)

  logical :: calc_lightning = .false.

  integer :: flsh_frq_ndx = -1
  integer :: cldtop_ndx = -1, cldbot_ndx = -1

  ! namelist parameter
  real(r8) :: lght_no_prd_factor = -huge(1._r8)

contains

  !-------------------------------------------------------------------------
  ! Read namelist options
  !-------------------------------------------------------------------------
  subroutine lightning_readnl(nlfile)
    use namelist_utils, only : find_group_name
    use spmd_utils,     only : mpicom, masterprocid, mpi_real8, mpi_success

    character(len=*), intent(in)  :: nlfile  ! filepath for file containing namelist input

    integer                       :: unitn, ierr
    character(len=*), parameter   :: subname = 'lightning_readnl'

    ! ===================
    ! Namelist definition
    ! ===================
    namelist /lightning_nl/ lght_no_prd_factor

    ! =============
    ! Read namelist
    ! =============
    if (masterproc) then
       open( newunit=unitn, file=trim(nlfile), status='old' )
       call find_group_name(unitn, 'lightning_nl', status=ierr)
       if (ierr == 0) then
          read(unitn, lightning_nl, iostat=ierr)
          if (ierr /= 0) then
             call endrun(subname // ':: ERROR reading namelist')
          end if
       end if
       close(unitn)
    end if

    ! ============================
    ! Broadcast namelist variables
    ! ============================
    call mpi_bcast(lght_no_prd_factor, 1, mpi_real8, masterprocid, mpicom, ierr)
    if (ierr/=mpi_success) then
       call endrun(subname//': MPI_BCAST ERROR: lght_no_prd_factor')
    end if

    if (masterproc) then
       write(iulog,*) subname,' lght_no_prd_factor: ',lght_no_prd_factor
    end if

  end subroutine lightning_readnl

  !-------------------------------------------------------------------------
  ! register phys buffer field for cloud to ground lightning flash frequency
  ! to pass to the mediator for land model
  !-------------------------------------------------------------------------
  subroutine lightning_register()

    call pbuf_add_field('LGHT_FLASH_FREQ','global',dtype_r8,(/pcols/),flsh_frq_ndx) ! per minute

  end subroutine lightning_register

  !-------------------------------------------------------------------------
  !-------------------------------------------------------------------------
  subroutine lightning_init( pbuf2d )
    !----------------------------------------------------------------------
    !       ... initialize the lightning module
    !----------------------------------------------------------------------
    use mo_constants,  only : pi

    use cam_history,   only : addfld, add_default, horiz_only
    use phys_control,  only : phys_getopts
    use time_manager,  only : is_first_step

    !----------------------------------------------------------------------
    !	... dummy args
    !----------------------------------------------------------------------
    type(physics_buffer_desc), pointer :: pbuf2d(:,:)

    !----------------------------------------------------------------------
    !	... local variables
    !----------------------------------------------------------------------
    integer  :: astat, err
    logical :: history_cesm_forcing
    character(len=512) :: errmsg
    integer            :: errflg
    character(len=*),parameter :: prefix = 'lightning_init: '

    cldtop_ndx = pbuf_get_index('CLDTOP',errcode=err)
    cldbot_ndx = pbuf_get_index('CLDBOT',errcode=err)
    calc_lightning = cldtop_ndx>0 .and. cldbot_ndx>0

    if (.not.calc_lightning) return

    call lightning_nox_init( masterproc, iulog, lght_no_prd_factor, &
         ngcols_p, pi, errmsg, errflg )
    if (errflg /= 0) then
       call endrun(prefix//trim(errmsg))
    end if

    if (calc_nox_prod) then

       allocate( prod_no(pcols,pver,begchunk:endchunk),stat=astat )
       if( astat /= 0 ) then
          write(iulog,*) prefix, 'failed to allocate prod_no; error = ',astat
          call endrun(prefix//'failed to allocate prod_no')
       end if

       call addfld( 'LNO_COL_PROD', horiz_only,  'I', 'Tg N yr-1', 'lightning column NO source' )
       call addfld( 'LNO_PROD',     (/ 'lev' /), 'I', 'molecules/cm3/s', 'lightning insitu NO source' )
       call addfld( 'FLASHENGY',    horiz_only,  'I', 'J', 'lightning flash energy' ) ! flash energy

       call phys_getopts( history_cesm_forcing_out = history_cesm_forcing )
       if ( history_cesm_forcing ) then
          call add_default('LNO_COL_PROD',1,' ')
       endif

       if (is_first_step()) then
          call pbuf_set_field(pbuf2d, flsh_frq_ndx, 0.0_r8)
       endif

    endif

    call addfld( 'FLASHFRQ', horiz_only,  'I', 'min-1', 'lightning flash rate' )    ! flash frequency in grid box per minute (PPP)
    call addfld( 'CLDHGT',   horiz_only,  'I', 'km',    'cloud top height' )        ! cloud top height
    call addfld( 'DCHGZONE', horiz_only,  'I', 'km',    'depth of discharge zone' ) ! depth of discharge zone
    call addfld( 'CGIC',     horiz_only,  'I', '1',     'ratio of cloud-ground/intracloud discharges' ) ! ratio of cloud-ground/intracloud discharges
    call addfld( 'LGHTNG_CLD2GRND', horiz_only,  'I', 'min-1', 'clound-to-ground lightning flash rate') ! clound to ground flash frequency

  end subroutine lightning_init

  !-------------------------------------------------------------------------
  !-------------------------------------------------------------------------
  subroutine lightning_no_prod( state, pbuf2d,  cam_in )
    !----------------------------------------------------------------------
    !	... set no production from lightning
    !----------------------------------------------------------------------
    use physics_types,    only : physics_state
    use physconst,        only : rga
    use mo_constants,     only : rearth
    use phys_grid,        only : get_rlat_all_p, get_wght_all_p
    use cam_history,      only : outfld
    use camsrfexch,       only : cam_in_t
    use shr_reprosum_mod, only : shr_reprosum_calc

    !----------------------------------------------------------------------
    !	... dummy args
    !----------------------------------------------------------------------
    type(physics_state), intent(in) :: state(begchunk:endchunk) ! physics state
    type(physics_buffer_desc), pointer :: pbuf2d(:,:)
    type(cam_in_t), intent(in) :: cam_in(begchunk:endchunk) ! physics state

    !----------------------------------------------------------------------
    !	... local variables
    !----------------------------------------------------------------------
    integer :: k, kk
    real(r8) :: glob_flashfreq     ! global flash frequency [s-1]
    real(r8) :: glob_noprod        ! global rate of no production [as tgn/yr]
    real(r8) :: wrk2(1)
    real(r8) :: dchgzone(pcols,begchunk:endchunk)           ! depth of discharge zone [km]
    real(r8) :: cldhgt(pcols,begchunk:endchunk)             ! cloud top height [km]
    real(r8) :: cgic(pcols,begchunk:endchunk)               ! cloud-ground/intracloud discharge ratio
    real(r8) :: flash_energy(pcols,begchunk:endchunk)       ! energy of flashes per second
    real(r8) :: prod_no_col(pcols,begchunk:endchunk)        ! column no production for the vertical distribution
    integer  :: ncol                                    ! columns per chunk
    integer  :: lchnk                                   ! chunk index
    real(r8),pointer :: cldtop(:)                       ! cloud top level index
    real(r8),pointer :: cldbot(:)                       ! cloud bottom level index
    real(r8) :: zmid(pcols,pver)                        ! geopot height above surface at midpoints (m)
    real(r8) :: zint(pcols,pver+1,begchunk:endchunk)    ! geopot height above surface at interfaces (m)
    real(r8) :: zsurf(pcols)                            ! geopot height above surface at interfaces (m)
    real(r8) :: rlats(pcols)                            ! column latitudes in chunks
    real(r8) :: wght(pcols)

    real(r8) :: glob_prod_no_col(pcols,begchunk:endchunk)
    real(r8) :: flash_freq(pcols,begchunk:endchunk)

    real(r8), pointer :: cld2grnd_flash_freq(:)

    if (.not.calc_lightning) return

    nullify(cld2grnd_flash_freq)

    !--------------------------------------------------------------------------------
    !	... per-chunk flash frequencies and column NO production (shared core)
    !--------------------------------------------------------------------------------
    Chunk_loop : do lchnk = begchunk,endchunk
       ncol  = state(lchnk)%ncol
       call pbuf_get_field(pbuf_get_chunk(pbuf2d,lchnk), flsh_frq_ndx, cld2grnd_flash_freq )
       call pbuf_get_field(pbuf_get_chunk(pbuf2d,lchnk), cldtop_ndx, cldtop )
       call pbuf_get_field(pbuf_get_chunk(pbuf2d,lchnk), cldbot_ndx, cldbot )
       zsurf(:ncol) = state(lchnk)%phis(:ncol)*rga
       call get_wght_all_p(lchnk, pcols, wght)

       do k = 1,pver
          zmid(:ncol,k)   = state(lchnk)%zm(:ncol,k) + zsurf(:ncol)
          zint(:ncol,k,lchnk) = state(lchnk)%zi(:ncol,k) + zsurf(:ncol)
       end do
       zint(:ncol,pver+1,lchnk) = state(lchnk)%zi(:ncol,pver+1) + zsurf(:ncol)

       call lightning_flash_rates( ncol, pver, rearth, state(lchnk)%t, zmid, zint(:,:,lchnk), &
            cldtop, cldbot, cam_in(lchnk)%landfrac, cam_in(lchnk)%ocnfrac, wght, &
            flash_freq(:,lchnk), cld2grnd_flash_freq, cldhgt(:,lchnk), dchgzone(:,lchnk), &
            cgic(:,lchnk), flash_energy(:,lchnk), prod_no_col(:,lchnk), glob_prod_no_col(:,lchnk) )

       call outfld( 'LGHTNG_CLD2GRND', cld2grnd_flash_freq, pcols, lchnk )
    end do Chunk_loop

    do lchnk = begchunk,endchunk
       call outfld( 'FLASHFRQ',     flash_freq(:,lchnk),       pcols, lchnk )
       call outfld( 'CGIC',         cgic(:,lchnk),             pcols, lchnk )
       call outfld( 'CLDHGT',       cldhgt(:,lchnk),           pcols, lchnk )
       call outfld( 'DCHGZONE',     dchgzone(:,lchnk),         pcols, lchnk )
    enddo

    if (.not.calc_nox_prod) return

    !--------------------------------------------------------------------------------
    ! 	... Accumulate global total, convert to flashes per second
    ! 	... Accumulate global NO production rate
    !--------------------------------------------------------------------------------
    kk = pcols*(endchunk-begchunk+1)
    call shr_reprosum_calc( flash_freq, wrk2, kk, kk, 1, commid=mpicom )
    glob_flashfreq = wrk2(1)/60._r8
    call shr_reprosum_calc( glob_prod_no_col, wrk2, kk, kk, 1, commid=mpicom )
    glob_noprod = wrk2(1)
    if( masterproc ) then
       write(iulog,*) ' '
       write(iulog,'(''Global flash freq (/s), lightning NOx (TgN/y) = '',2f10.4)') &
            glob_flashfreq, glob_noprod
    end if

    prod_no(:,:,:) = 0._r8
    if( glob_noprod > 0._r8 ) then
       !--------------------------------------------------------------------------------
       !	... Distribute production up to cloud top [Pickering et al., 1998 (JGR)]
       !--------------------------------------------------------------------------------
       do lchnk = begchunk,endchunk
          call get_rlat_all_p(lchnk, pcols, rlats)
          ncol = state(lchnk)%ncol
          call pbuf_get_field(pbuf_get_chunk(pbuf2d,lchnk), cldtop_ndx, cldtop )
          call lightning_no_vertical_dist( ncol, pver, cldtop, &
               cldhgt(:,lchnk), rlats, cam_in(lchnk)%landfrac, prod_no_col(:,lchnk), &
               zint(:,:,lchnk), prod_no(:,:,lchnk) )
       end do
    end if

    !--------------------------------------------------------------------------------
    !       ... output lightning no production to history file
    !--------------------------------------------------------------------------------
    do lchnk = begchunk,endchunk
       call outfld( 'LNO_PROD',     prod_no(:,:,lchnk),        pcols, lchnk )
       call outfld( 'LNO_COL_PROD', glob_prod_no_col(:,lchnk), pcols, lchnk )
       call outfld( 'FLASHENGY',    flash_energy(:,lchnk),     pcols, lchnk )
    enddo

  end subroutine lightning_no_prod

end module mo_lightning
