! SPDX-FileCopyrightText: 2026 DOPAMINE contributors
! SPDX-License-Identifier: AGPL-3.0-only
!> Wall shear stress sampling on boundary patches with time statistics and a log-law proxy.
module mod_wall_sampling
  use mod_kinds
  use mod_parameters
  use mod_mesh
  use mod_viscous, only: ortho_weight
  use mod_fv_solver, only: FVSolver
  use mod_sampling_types
  use mpi_f08
  use netcdf
  implicit none
  private

  public :: WallSamplingCollector
  public :: wall_sampling_init
  public :: wall_sampling_is_due
  public :: wall_sampling_sample
  public :: wall_sampling_checkpoint
  public :: wall_sampling_finalize
  public :: wall_face_traction
  public :: wall_face_tau
  public :: wall_law_utau
  public :: wall_stats_accumulate
  public :: LAW_LOG, LAW_ROUGH, LAW_REICHARDT

  integer(ip), parameter :: LAW_LOG = 1, LAW_ROUGH = 2, LAW_REICHARDT = 3
  integer(ip), parameter :: N_MOM = 7    ! per vector: sum w*v (3), sum w*v**2 (3), sum w*|v| (1)
  integer(ip), parameter :: N_STATIC = 9 ! centre (3), normal (3), area, patch, probe-cell distance
  integer(ip), parameter :: MAX_WALL_PATCHES = 32

  ! Reichardt (1951) constants, identical to mod_wall_model.
  real(rp), parameter :: REICH_A1_INV = 1.0_rp / 11.0_rp
  real(rp), parameter :: REICH_A2 = 0.33_rp

  type :: WallSampleObject
    logical            :: active = .false.
    type(WallSampleDef) :: def
    integer(ip)        :: law = LAW_LOG
    integer(ip)        :: n_vec = 1  ! 1 = tau_w, 2 = tau_w and tau_proxy
    integer(ip)        :: n_patches = 0
    character(len=128) :: patch_names(MAX_WALL_PATCHES) = ''
    integer(ip)        :: n_local = 0
    integer(ip)        :: n_global = 0
    integer(ip), allocatable :: face(:)        ! global face index n_int + f_bnd
    integer(ip), allocatable :: patch_idx(:)   ! index into patch_names
    integer(ip), allocatable :: probe_cell(:)
    real(rp),    allocatable :: probe_dx(:,:)  ! (3, n_local) probe point minus probe-cell centroid
    real(rp),    allocatable :: probe_y(:)     ! wall distance of the probe-cell centroid
    real(rp),    allocatable :: acc(:,:)       ! (N_MOM*n_vec, n_local) time-weighted moments
    real(rp)    :: w_sum = 0.0_rp
    real(rp)    :: t_last = 0.0_rp
    real(rp)    :: t_start = 0.0_rp
    integer(ip) :: n_samples = 0
    logical     :: started = .false.
    integer(ip), allocatable :: counts(:), displs(:), perm(:)  ! root: gather layout and sorted order
    real(rp),    allocatable :: static_g(:,:)  ! root, init only: (N_STATIC, n_global) sorted geometry
    real(rp)    :: checksum = 0.0_rp
    integer(ip) :: ncid = -1
    integer(ip) :: var_time = -1, var_tau = -1, var_proxy = -1
    integer(ip) :: var_mean(2) = -1, var_sq(2) = -1, var_mag(2) = -1
    integer(ip) :: var_wsum = -1, var_tstart = -1, var_tend = -1, var_nsamp = -1
    integer(ip) :: records = 0
  end type WallSampleObject

  type, public :: WallSamplingCollector
    logical            :: active = .false.
    character(len=256) :: prefix = 'dopamine'
    integer(ip)        :: rank = 0
    type(MPI_Comm)     :: comm
    integer(ip)        :: n_obj = 0
    type(WallSampleObject), allocatable :: obj(:)
  end type WallSamplingCollector

contains

  !> Build face lists, probe cells and the global order; open outputs and restore statistics on restart.
  subroutine wall_sampling_init(ws, prefix, msh, rank, n_walls, walls, restart_dir, restart_step, restart_time)
    type(WallSamplingCollector), intent(inout) :: ws
    character(len=*),            intent(in)    :: prefix
    type(Mesh),                  intent(in)    :: msh
    integer(ip),                 intent(in)    :: rank
    integer(ip),                 intent(in)    :: n_walls
    type(WallSampleDef),         intent(in)    :: walls(:)
    character(len=*),            intent(in)    :: restart_dir
    integer(ip),                 intent(in)    :: restart_step
    real(rp),                    intent(in)    :: restart_time  ! negative = fresh run

    integer(ip) :: i, n

    ws%active = .false.
    ws%prefix = trim(prefix)
    ws%rank = rank
    ws%comm = msh%comm
    n = 0
    do i = 1, n_walls
      if (walls(i)%enabled .and. (walls(i)%write_frequency > 0 .or. walls(i)%stats_frequency > 0)) n = n + 1
    end do
    if (n == 0) return

    allocate(ws%obj(n))
    ws%n_obj = 0
    do i = 1, n_walls
      if (.not. (walls(i)%enabled .and. (walls(i)%write_frequency > 0 .or. walls(i)%stats_frequency > 0))) cycle
      ws%n_obj = ws%n_obj + 1
      call init_object(ws, ws%obj(ws%n_obj), walls(i), msh)
      if (restart_time >= 0.0_rp) call restore_statistics(ws, ws%obj(ws%n_obj), restart_dir, restart_step)
      if (ws%rank == 0) call open_output(ws, ws%obj(ws%n_obj), restart_time)
      if (allocated(ws%obj(ws%n_obj)%static_g)) deallocate(ws%obj(ws%n_obj)%static_g)
    end do
    ws%active = .true.
  end subroutine wall_sampling_init

  !> Whether any wall object accumulates or writes at this step.
  logical function wall_sampling_is_due(ws, step) result(due)
    type(WallSamplingCollector), intent(in) :: ws
    integer(ip),                 intent(in) :: step
    integer(ip) :: i

    due = .false.
    if (.not. ws%active) return
    do i = 1, ws%n_obj
      if (stats_due(ws%obj(i), step) .or. write_due(ws%obj(i), step)) then
        due = .true.
        return
      end if
    end do
  end function wall_sampling_is_due

  !> Accumulate statistics and write records for the objects due at this step (collective).
  subroutine wall_sampling_sample(ws, solver, time, step)
    type(WallSamplingCollector), intent(inout) :: ws
    type(FVSolver),              intent(in)    :: solver
    real(rp),                    intent(in)    :: time
    integer(ip),                 intent(in)    :: step

    integer(ip) :: i
    real(rp), allocatable :: vals(:,:)

    if (.not. ws%active) return
    do i = 1, ws%n_obj
      associate(o => ws%obj(i))
        if (.not. (stats_due(o, step) .or. write_due(o, step))) cycle
        allocate(vals(3 * o%n_vec, o%n_local))
        call compute_local_values(o, solver, vals)
        if (stats_due(o, step)) call accumulate_object(o, vals, time)
        if (write_due(o, step)) call write_object(ws, o, vals, time)
        deallocate(vals)
      end associate
    end do
  end subroutine wall_sampling_sample

  !> Store the statistics state next to a checkpoint so a restart continues it exactly (collective).
  subroutine wall_sampling_checkpoint(ws, checkpoint_dir, step)
    type(WallSamplingCollector), intent(inout) :: ws
    character(len=*),            intent(in)    :: checkpoint_dir
    integer(ip),                 intent(in)    :: step

    integer(ip) :: i, ncid, dim_face, dim_mom, var_acc, var_s(5)
    real(rp), allocatable :: acc_g(:,:)
    character(len=512) :: fname

    if (.not. ws%active) return
    do i = 1, ws%n_obj
      associate(o => ws%obj(i))
        if (o%def%stats_frequency <= 0) cycle
        call gather_sorted(ws, o, o%acc, acc_g)
        if (ws%rank == 0) then
          fname = sidecar_name(checkpoint_dir, o%def%name, step)
          call check_nc(nf90_create(trim(fname), ior(nf90_clobber, nf90_64bit_offset), ncid), 'create sidecar')
          call check_nc(nf90_def_dim(ncid, 'face', max(1_ip, o%n_global), dim_face), 'def_dim face')
          call check_nc(nf90_def_dim(ncid, 'moment', N_MOM * o%n_vec, dim_mom), 'def_dim moment')
          call check_nc(nf90_def_var(ncid, 'acc', nf90_double, [dim_mom, dim_face], var_acc), 'def_var acc')
          call check_nc(nf90_def_var(ncid, 'w_sum', nf90_double, var_s(1)), 'def_var w_sum')
          call check_nc(nf90_def_var(ncid, 't_last', nf90_double, var_s(2)), 'def_var t_last')
          call check_nc(nf90_def_var(ncid, 't_start', nf90_double, var_s(3)), 'def_var t_start')
          call check_nc(nf90_def_var(ncid, 'n_samples', nf90_int, var_s(4)), 'def_var n_samples')
          call check_nc(nf90_def_var(ncid, 'checksum', nf90_double, var_s(5)), 'def_var checksum')
          call check_nc(nf90_put_att(ncid, nf90_global, 'started', merge(1_ip, 0_ip, o%started)), 'put_att')
          call check_nc(nf90_enddef(ncid), 'enddef sidecar')
          if (o%n_global > 0) call check_nc(nf90_put_var(ncid, var_acc, acc_g), 'put acc')
          call check_nc(nf90_put_var(ncid, var_s(1), o%w_sum), 'put w_sum')
          call check_nc(nf90_put_var(ncid, var_s(2), o%t_last), 'put t_last')
          call check_nc(nf90_put_var(ncid, var_s(3), o%t_start), 'put t_start')
          call check_nc(nf90_put_var(ncid, var_s(4), o%n_samples), 'put n_samples')
          call check_nc(nf90_put_var(ncid, var_s(5), o%checksum), 'put checksum')
          call check_nc(nf90_close(ncid), 'close sidecar')
        end if
        if (allocated(acc_g)) deallocate(acc_g)
      end associate
    end do
  end subroutine wall_sampling_checkpoint

  !> Write the final means and close the files (collective).
  subroutine wall_sampling_finalize(ws)
    type(WallSamplingCollector), intent(inout) :: ws
    integer(ip) :: i

    if (.not. ws%active) return
    do i = 1, ws%n_obj
      if (ws%obj(i)%def%stats_frequency > 0) call write_means(ws, ws%obj(i))
      if (ws%rank == 0 .and. ws%obj(i)%ncid >= 0) call check_nc(nf90_close(ws%obj(i)%ncid), 'close')
      ws%obj(i)%ncid = -1
    end do
    deallocate(ws%obj)
    ws%n_obj = 0
    ws%active = .false.
  end subroutine wall_sampling_finalize

  !> Force per unit area the boundary face f exerts on the fluid, as applied by the momentum equation.
  pure function wall_face_traction(msh, f, nu, U, nu_sgs, grad_U, U_bnd, tau_w_bnd) result(s)
    type(Mesh),  intent(in) :: msh
    integer(ip), intent(in) :: f
    real(rp),    intent(in) :: nu, U(:,:), nu_sgs(:), grad_U(:,:,:), U_bnd(:,:), tau_w_bnd(:,:)
    real(rp) :: s(3)

    integer(ip) :: o, f_bnd, k, bc_id
    real(rp) :: sf(3), d_on(3), d_on_len, s_dot_dhat, dn_perp(3), w_ortho, nu_eff

    f_bnd = f - msh%n_int_faces
    bc_id = msh%patches(msh%faces(f)%patch_id)%bc_id
    if (bc_id == BC_WALL_MODEL) then
      s = tau_w_bnd(:, f_bnd)
      return
    end if
    ! Same Jasak split as the generic boundary branch of viscous_rhs_vector.
    o = msh%faces(f)%owner
    sf = msh%faces(f)%sf
    nu_eff = nu + nu_sgs(o)
    d_on = msh%faces(f)%centre - msh%cells(o)%centroid
    d_on_len = sqrt(sum(d_on**2)) + SMALL
    s_dot_dhat = dot_product(sf, d_on) / d_on_len
    dn_perp = sf - (s_dot_dhat / d_on_len) * d_on
    w_ortho = ortho_weight(s_dot_dhat, msh%faces(f)%area)
    do k = 1, 3
      s(k) = nu_eff * ((U_bnd(k, f_bnd) - U(k, o)) * w_ortho / d_on_len &
                       + dot_product(grad_U(:, k, o), dn_perp) &
                       + dot_product(grad_U(k, :, o), sf))
    end do
    s = s / msh%faces(f)%area
  end function wall_face_traction

  !> Tangential stress the fluid exerts on the wall (along the near-wall flow) from the traction on the fluid.
  pure function wall_face_tau(s, n) result(tau)
    real(rp), intent(in) :: s(3), n(3)
    real(rp) :: tau(3)
    tau = -(s - dot_product(s, n) * n)
  end function wall_face_tau

  !> Friction velocity from the wall-parallel speed u_t at wall distance h for the selected wall law.
  pure function wall_law_utau(law, u_t, h, nu, kappa, B, z0) result(u_tau)
    integer(ip), intent(in) :: law
    real(rp),    intent(in) :: u_t, h, nu, kappa, B, z0
    real(rp) :: u_tau

    integer(ip) :: iter
    real(rp) :: yplus, uplus, duplus, f, df, u_new, c_buf, e1, e2
    integer(ip), parameter :: MAX_ITER = 100
    real(rp), parameter :: TOL = 1.0e-13_rp

    u_tau = 0.0_rp
    if (u_t <= SMALL .or. h <= SMALL) return
    if (law == LAW_ROUGH) then
      u_tau = kappa * u_t / log(h / z0)
      return
    end if

    c_buf = B - log(kappa) / kappa
    u_tau = max(0.01_rp * u_t, sqrt(nu * u_t / h))
    do iter = 1, MAX_ITER
      yplus = u_tau * h / nu
      if (law == LAW_LOG) then
        uplus = log(yplus) / kappa + B
        duplus = 1.0_rp / (kappa * yplus)
      else
        e1 = exp(-yplus * REICH_A1_INV)
        e2 = exp(-REICH_A2 * yplus)
        uplus = log(1.0_rp + kappa * yplus) / kappa + c_buf * (1.0_rp - e1 - yplus * REICH_A1_INV * e2)
        duplus = 1.0_rp / (1.0_rp + kappa * yplus) &
               + c_buf * (REICH_A1_INV * e1 - REICH_A1_INV * e2 + yplus * REICH_A1_INV * REICH_A2 * e2)
      end if
      ! F(u_tau) = u_t/u_tau - u+(y+) is monotone decreasing; bound the step against overshoot.
      f = u_t / u_tau - uplus
      df = -u_t / u_tau**2 - duplus * h / nu
      u_new = min(max(u_tau - f / df, 0.1_rp * u_tau), 10.0_rp * u_tau)
      if (abs(u_new - u_tau) < TOL * u_new) then
        u_tau = u_new
        exit
      end if
      u_tau = u_new
    end do
  end function wall_law_utau

  !> Add one sample of n_vec 3-vectors per face with weight w to the moment sums.
  pure subroutine wall_stats_accumulate(acc, vals, w)
    real(rp), intent(inout) :: acc(:,:)  ! (N_MOM*n_vec, n)
    real(rp), intent(in)    :: vals(:,:)  ! (3*n_vec, n)
    real(rp), intent(in)    :: w

    integer(ip) :: i, g, b, v
    do i = 1, size(vals, 2)
      do g = 0, size(vals, 1) / 3 - 1
        b = N_MOM * g
        v = 3 * g
        acc(b+1:b+3, i) = acc(b+1:b+3, i) + w * vals(v+1:v+3, i)
        acc(b+4:b+6, i) = acc(b+4:b+6, i) + w * vals(v+1:v+3, i)**2
        acc(b+7, i) = acc(b+7, i) + w * sqrt(sum(vals(v+1:v+3, i)**2))
      end do
    end do
  end subroutine wall_stats_accumulate

  subroutine init_object(ws, o, def, msh)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o
    type(WallSampleDef),         intent(in)    :: def
    type(Mesh),                  intent(in)    :: msh

    integer(ip) :: p, q, j, k, f, f_bnd, n, ierr, c, n_short, n_short_g
    integer(ip), allocatable :: patch_map(:)
    logical :: found, found_g
    real(rp) :: n_in(3), x_s(3)

    o%def = def
    o%active = .true.
    o%n_vec = merge(2_ip, 1_ip, def%proxy)
    select case (trim(def%proxy_law))
    case ('log');       o%law = LAW_LOG
    case ('rough');     o%law = LAW_ROUGH
    case ('reichardt'); o%law = LAW_REICHARDT
    case default
      error stop 'wall sampling: wall_proxy_law must be log, rough or reichardt'
    end select
    if (def%proxy) then
      if (def%proxy_height <= 0.0_rp) error stop 'wall sampling: wall_proxy_height must be > 0'
      if (def%proxy_kappa <= 0.0_rp) error stop 'wall sampling: wall_proxy_kappa must be > 0'
      if (o%law == LAW_ROUGH .and. (def%proxy_z0 <= 0.0_rp .or. def%proxy_height <= def%proxy_z0)) &
        error stop 'wall sampling: rough law needs 0 < wall_proxy_z0 < wall_proxy_height'
    end if

    call split_names(def%patches, o%patch_names, o%n_patches)
    if (o%n_patches == 0) error stop 'wall sampling: wall_patches is empty'

    ! Map mesh patches to object patch indices; every name must exist on some rank.
    allocate(patch_map(msh%n_patches), source=0_ip)
    do j = 1, o%n_patches
      found = .false.
      do p = 1, msh%n_patches
        if (lower(trim(msh%patches(p)%name)) /= lower(trim(o%patch_names(j)))) cycle
        if (msh%patches(p)%bc_id == BC_PERIODIC) error stop 'wall sampling: periodic patches have no wall stress'
        patch_map(p) = j
        found = .true.
      end do
      call MPI_Allreduce(found, found_g, 1, MPI_LOGICAL, MPI_LOR, ws%comm, ierr)
      if (.not. found_g) then
        if (ws%rank == 0) write(*, '(A)') ' Wall sampling: unknown patch '//trim(o%patch_names(j))
        error stop 'wall sampling: unknown patch name in wall_patches'
      end if
    end do

    n = 0
    do p = 1, msh%n_patches
      if (patch_map(p) > 0) n = n + msh%patches(p)%n_faces
    end do
    o%n_local = n
    allocate(o%face(n), o%patch_idx(n), o%probe_cell(n), o%probe_dx(3, n), o%probe_y(n))
    o%probe_cell = -1
    o%probe_dx = 0.0_rp
    o%probe_y = 0.0_rp
    k = 0
    do p = 1, msh%n_patches
      if (patch_map(p) == 0) cycle
      do q = 1, msh%patches(p)%n_faces
        f_bnd = msh%patches(p)%start_face + q - 1
        k = k + 1
        o%face(k) = msh%n_int_faces + f_bnd
        o%patch_idx(k) = patch_map(p)
      end do
    end do

    ! Probe cell nearest to h along the inward walk; linear reconstruction closes the remaining offset.
    n_short = 0
    if (def%proxy) then
      do k = 1, n
        f = o%face(k)
        call find_probe_cell(msh, f, def%proxy_height, c, o%probe_y(k))
        o%probe_cell(k) = c
        n_in = -msh%faces(f)%normal
        x_s = msh%faces(f)%centre + def%proxy_height * n_in
        o%probe_dx(:, k) = x_s - msh%cells(c)%centroid
        if (abs(o%probe_y(k) - def%proxy_height) > 0.5_rp * def%proxy_height) n_short = n_short + 1
      end do
      call MPI_Reduce(n_short, n_short_g, 1, MPI_INTEGER, MPI_SUM, 0, ws%comm, ierr)
      if (ws%rank == 0 .and. n_short_g > 0) write(*, '(A,I0,A)') ' Wall sampling '//trim(def%name)//': ', &
        n_short_g, ' probe(s) reconstruct over more than h/2 (coarse cells or halo stop)'
    end if

    allocate(o%acc(N_MOM * o%n_vec, n), source=0.0_rp)
    call build_global_order(ws, o, msh)
  end subroutine init_object

  !> Walk inward from wall face f (as the wall model does) to the cell whose centroid wall distance is nearest h.
  subroutine find_probe_cell(msh, f, h, cell, y)
    type(Mesh),  intent(in)  :: msh
    integer(ip), intent(in)  :: f
    real(rp),    intent(in)  :: h
    integer(ip), intent(out) :: cell
    real(rp),    intent(out) :: y

    integer(ip), parameter :: MAX_WALK = 50
    integer(ip) :: step, fi, fj, other, best
    real(rp) :: n_in(3), x_w(3), dist, best_dist

    n_in = -msh%faces(f)%normal
    x_w = msh%faces(f)%centre
    cell = msh%faces(f)%owner
    y = dot_product(msh%cells(cell)%centroid - x_w, n_in)
    do step = 1, MAX_WALK
      ! Ghost cells carry halo data but no face list, so the walk stops there.
      if (cell > msh%n_cells .or. .not. allocated(msh%cell_faces)) exit
      best = -1
      best_dist = y
      do fi = msh%cells(cell)%face_offset, msh%cells(cell)%face_offset + msh%cells(cell)%n_faces - 1
        fj = msh%cell_faces(fi)
        if (msh%faces(fj)%neighbour < 1) cycle
        other = msh%faces(fj)%owner
        if (other == cell) other = msh%faces(fj)%neighbour
        dist = dot_product(msh%cells(other)%centroid - x_w, n_in)
        if (dist > best_dist) then
          best_dist = dist
          best = other
        end if
      end do
      if (best < 1) exit
      if (abs(best_dist - h) >= abs(y - h)) exit
      cell = best
      y = best_dist
    end do
  end subroutine find_probe_cell

  !> Sort the faces of all ranks once on root by (patch, owner global id, centre) so output is np-independent.
  subroutine build_global_order(ws, o, msh)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o
    type(Mesh),                  intent(in)    :: msh

    integer(ip) :: k, f, nranks, ierr, r
    real(rp), allocatable :: keys(:,:), keys_g(:,:), st(:,:)

    call MPI_Comm_size(ws%comm, nranks, ierr)
    allocate(o%counts(nranks), o%displs(nranks))
    call MPI_Allgather(o%n_local, 1, MPI_INTEGER, o%counts, 1, MPI_INTEGER, ws%comm, ierr)
    o%n_global = sum(o%counts)
    o%displs(1) = 0
    do r = 2, nranks
      o%displs(r) = o%displs(r-1) + o%counts(r-1)
    end do

    allocate(keys(5, o%n_local))
    do k = 1, o%n_local
      f = o%face(k)
      keys(1, k) = real(o%patch_idx(k), rp)
      keys(2, k) = 0.0_rp
      if (allocated(msh%global_id)) keys(2, k) = real(msh%global_id(msh%faces(f)%owner), rp)
      keys(3:5, k) = msh%faces(f)%centre
    end do
    call gather_raw(ws, o, keys, keys_g)
    if (ws%rank == 0) then
      allocate(o%perm(o%n_global))
      call sort_keys(keys_g, o%perm)
      o%checksum = 0.0_rp
      do k = 1, o%n_global
        o%checksum = o%checksum + sum(abs(keys_g(3:5, k)))
      end do
    end if

    allocate(st(N_STATIC, o%n_local))
    do k = 1, o%n_local
      f = o%face(k)
      st(1:3, k) = msh%faces(f)%centre
      st(4:6, k) = msh%faces(f)%normal
      st(7, k) = msh%faces(f)%area
      st(8, k) = real(o%patch_idx(k), rp)
      st(9, k) = o%probe_y(k)
    end do
    call gather_sorted(ws, o, st, o%static_g)
  end subroutine build_global_order

  !> Instantaneous tau_w (and proxy) on the local faces of one object.
  subroutine compute_local_values(o, solver, vals)
    type(WallSampleObject), intent(in)  :: o
    type(FVSolver),         intent(in)  :: solver
    real(rp),               intent(out) :: vals(:,:)

    integer(ip) :: k, f, c, j
    real(rp) :: s(3), n(3), us(3), ut(3), utm, u_tau

    do k = 1, o%n_local
      f = o%face(k)
      n = solver%mesh%faces(f)%normal
      s = wall_face_traction(solver%mesh, f, solver%params%nu, solver%U, solver%nu_sgs, solver%grad_U, &
                             solver%U_bnd, solver%tau_w_bnd)
      vals(1:3, k) = wall_face_tau(s, n)
      if (o%n_vec < 2) cycle
      c = o%probe_cell(k)
      do j = 1, 3
        us(j) = solver%U(j, c) + dot_product(solver%grad_U(:, j, c), o%probe_dx(:, k))
      end do
      ut = us - dot_product(us, n) * n
      utm = sqrt(sum(ut**2))
      u_tau = wall_law_utau(o%law, utm, o%def%proxy_height, solver%params%nu, o%def%proxy_kappa, &
                            o%def%proxy_B, o%def%proxy_z0)
      vals(4:6, k) = 0.0_rp
      if (utm > SMALL) vals(4:6, k) = u_tau**2 * ut / utm
    end do
  end subroutine compute_local_values

  !> Time-weighted accumulation (weight = time since the previous accumulation); no communication.
  subroutine accumulate_object(o, vals, time)
    type(WallSampleObject), intent(inout) :: o
    real(rp),               intent(in)    :: vals(:,:)
    real(rp),               intent(in)    :: time
    real(rp) :: w

    if (time < o%def%stats_start_time - 1.0e-12_rp * max(1.0_rp, abs(time))) return
    if (.not. o%started) then
      o%started = .true.
      o%t_start = time
      o%t_last = time
      return
    end if
    w = time - o%t_last
    if (w <= 0.0_rp) return
    call wall_stats_accumulate(o%acc, vals, w)
    o%w_sum = o%w_sum + w
    o%n_samples = o%n_samples + 1
    o%t_last = time
  end subroutine accumulate_object

  subroutine write_object(ws, o, vals, time)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o
    real(rp),                    intent(in)    :: vals(:,:)
    real(rp),                    intent(in)    :: time

    real(rp), allocatable :: vals_g(:,:)
    integer(ip) :: t

    if (o%def%write_instantaneous) then
      call gather_sorted(ws, o, vals, vals_g)
      if (ws%rank == 0) then
        t = o%records + 1
        call check_nc(nf90_put_var(o%ncid, o%var_time, [time], start=[t], count=[1]), 'put time')
        if (o%n_global > 0) then
          call check_nc(nf90_put_var(o%ncid, o%var_tau, vals_g(1:3, :), start=[1, 1, t], &
                                     count=[3, o%n_global, 1]), 'put tau_w')
          if (o%n_vec > 1) call check_nc(nf90_put_var(o%ncid, o%var_proxy, vals_g(4:6, :), start=[1, 1, t], &
                                                      count=[3, o%n_global, 1]), 'put tau_proxy')
        end if
        o%records = t
      end if
    end if
    if (o%def%stats_frequency > 0) call write_means(ws, o)
    if (ws%rank == 0) call check_nc(nf90_sync(o%ncid), 'sync')
  end subroutine write_object

  !> Overwrite the mean, mean-square and mean-magnitude variables with the current averages (collective).
  subroutine write_means(ws, o)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o

    real(rp), allocatable :: mom(:,:), mom_g(:,:)
    integer(ip) :: g, b

    allocate(mom(N_MOM * o%n_vec, o%n_local))
    mom = 0.0_rp
    if (o%w_sum > 0.0_rp) mom = o%acc / o%w_sum
    call gather_sorted(ws, o, mom, mom_g)
    if (ws%rank /= 0) return
    if (o%n_global > 0) then
      do g = 1, o%n_vec
        b = N_MOM * (g - 1)
        call check_nc(nf90_put_var(o%ncid, o%var_mean(g), mom_g(b+1:b+3, :)), 'put mean')
        call check_nc(nf90_put_var(o%ncid, o%var_sq(g), mom_g(b+4:b+6, :)), 'put sqmean')
        call check_nc(nf90_put_var(o%ncid, o%var_mag(g), mom_g(b+7, :)), 'put magmean')
      end do
    end if
    call check_nc(nf90_put_var(o%ncid, o%var_wsum, o%w_sum), 'put avg_weight')
    call check_nc(nf90_put_var(o%ncid, o%var_tstart, o%t_start), 'put avg_t_start')
    call check_nc(nf90_put_var(o%ncid, o%var_tend, o%t_last), 'put avg_t_end')
    call check_nc(nf90_put_var(o%ncid, o%var_nsamp, o%n_samples), 'put avg_n_samples')
  end subroutine write_means

  !> Read the checkpoint sidecar; on a missing or mismatched file the average restarts at the restart time.
  subroutine restore_statistics(ws, o, restart_dir, restart_step)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o
    character(len=*),            intent(in)    :: restart_dir
    integer(ip),                 intent(in)    :: restart_step

    integer(ip) :: ncid, dimid, n_file, n_mom_file, varid, stat, ierr, started, ints(2)
    real(rp) :: reals(4), chk
    real(rp), allocatable :: acc_g(:,:)
    logical :: ok, exists
    character(len=512) :: fname

    if (o%def%stats_frequency <= 0) return
    ok = .false.
    reals = 0.0_rp
    ints = 0
    if (ws%rank == 0) then
      fname = sidecar_name(restart_dir, o%def%name, restart_step)
      inquire(file=trim(fname), exist=exists)
      if (exists) exists = (nf90_open(trim(fname), nf90_nowrite, ncid) == nf90_noerr)
      if (exists) then
        stat = nf90_inq_dimid(ncid, 'face', dimid)
        if (stat == nf90_noerr) stat = nf90_inquire_dimension(ncid, dimid, len=n_file)
        if (stat == nf90_noerr) stat = nf90_inq_dimid(ncid, 'moment', dimid)
        if (stat == nf90_noerr) stat = nf90_inquire_dimension(ncid, dimid, len=n_mom_file)
        if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'checksum', varid)
        if (stat == nf90_noerr) stat = nf90_get_var(ncid, varid, chk)
        ok = (stat == nf90_noerr)
        if (ok) ok = (n_file == max(1_ip, o%n_global) .and. n_mom_file == N_MOM * o%n_vec)
        if (ok) ok = (abs(chk - o%checksum) <= 1.0e-9_rp * max(1.0_rp, abs(o%checksum)))
        if (ok) then
          allocate(acc_g(n_mom_file, n_file))
          call check_nc(nf90_inq_varid(ncid, 'acc', varid), 'inq acc')
          call check_nc(nf90_get_var(ncid, varid, acc_g), 'get acc')
          call check_nc(nf90_inq_varid(ncid, 'w_sum', varid), 'inq w_sum')
          call check_nc(nf90_get_var(ncid, varid, reals(1)), 'get w_sum')
          call check_nc(nf90_inq_varid(ncid, 't_last', varid), 'inq t_last')
          call check_nc(nf90_get_var(ncid, varid, reals(2)), 'get t_last')
          call check_nc(nf90_inq_varid(ncid, 't_start', varid), 'inq t_start')
          call check_nc(nf90_get_var(ncid, varid, reals(3)), 'get t_start')
          call check_nc(nf90_inq_varid(ncid, 'n_samples', varid), 'inq n_samples')
          call check_nc(nf90_get_var(ncid, varid, ints(1)), 'get n_samples')
          call check_nc(nf90_get_att(ncid, nf90_global, 'started', started), 'get started')
          ints(2) = started
        end if
        stat = nf90_close(ncid)
      end if
      if (.not. ok) write(*, '(A)') ' Wall sampling '//trim(o%def%name)// &
        ': no matching statistics sidecar; averaging restarts now.'
    end if
    call MPI_Bcast(ok, 1, MPI_LOGICAL, 0, ws%comm, ierr)
    if (.not. ok) return
    call MPI_Bcast(reals, 4, MPI_DOUBLE_PRECISION, 0, ws%comm, ierr)
    call MPI_Bcast(ints, 2, MPI_INTEGER, 0, ws%comm, ierr)
    o%w_sum = reals(1)
    o%t_last = reals(2)
    o%t_start = reals(3)
    o%n_samples = ints(1)
    o%started = (ints(2) /= 0)
    call scatter_sorted(ws, o, acc_g, o%acc)
  end subroutine restore_statistics

  !> Create the sample file, or continue it after a restart, dropping records past restart_time.
  subroutine open_output(ws, o, restart_time)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(inout) :: o
    real(rp),                    intent(in)    :: restart_time

    character(len=512) :: fname
    integer(ip) :: dim_time, dim_face, dim_vec, var_c, var_n, var_a, var_p, var_y, g
    character(len=16) :: tag(2)
    character(len=1024) :: plist

    tag = [character(len=16) :: 'tau_w', 'tau_proxy']
    fname = trim(ws%prefix)//'_sample_wall_'//trim(o%def%name)//'.nc'
    if (restart_time >= 0.0_rp) then
      if (reopen_output(o, trim(fname), restart_time)) return
    end if

    call check_nc(nf90_create(trim(fname), ior(nf90_clobber, nf90_64bit_offset), o%ncid), 'create '//trim(fname))
    call check_nc(nf90_def_dim(o%ncid, 'time', nf90_unlimited, dim_time), 'def_dim time')
    call check_nc(nf90_def_dim(o%ncid, 'face', max(1_ip, o%n_global), dim_face), 'def_dim face')
    call check_nc(nf90_def_dim(o%ncid, 'vec', 3, dim_vec), 'def_dim vec')
    call check_nc(nf90_def_var(o%ncid, 'coords', nf90_double, [dim_vec, dim_face], var_c), 'def coords')
    call check_nc(nf90_def_var(o%ncid, 'normal', nf90_double, [dim_vec, dim_face], var_n), 'def normal')
    call check_nc(nf90_def_var(o%ncid, 'area', nf90_double, [dim_face], var_a), 'def area')
    call check_nc(nf90_def_var(o%ncid, 'patch', nf90_int, [dim_face], var_p), 'def patch')
    if (o%n_vec > 1) call check_nc(nf90_def_var(o%ncid, 'probe_cell_y', nf90_double, [dim_face], var_y), 'def y')
    call check_nc(nf90_def_var(o%ncid, 'time', nf90_double, [dim_time], o%var_time), 'def time')
    if (o%def%write_instantaneous) then
      call check_nc(nf90_def_var(o%ncid, 'tau_w', nf90_double, [dim_vec, dim_face, dim_time], o%var_tau), 'def tau')
      if (o%n_vec > 1) call check_nc(nf90_def_var(o%ncid, 'tau_proxy', nf90_double, &
                                                  [dim_vec, dim_face, dim_time], o%var_proxy), 'def proxy')
    end if
    if (o%def%stats_frequency > 0) then
      do g = 1, o%n_vec
        call check_nc(nf90_def_var(o%ncid, trim(tag(g))//'_mean', nf90_double, [dim_vec, dim_face], &
                                   o%var_mean(g)), 'def mean')
        call check_nc(nf90_def_var(o%ncid, trim(tag(g))//'_sqmean', nf90_double, [dim_vec, dim_face], &
                                   o%var_sq(g)), 'def sqmean')
        call check_nc(nf90_def_var(o%ncid, trim(tag(g))//'_mag_mean', nf90_double, [dim_face], &
                                   o%var_mag(g)), 'def magmean')
      end do
      call check_nc(nf90_def_var(o%ncid, 'avg_weight', nf90_double, o%var_wsum), 'def avg_weight')
      call check_nc(nf90_def_var(o%ncid, 'avg_t_start', nf90_double, o%var_tstart), 'def avg_t_start')
      call check_nc(nf90_def_var(o%ncid, 'avg_t_end', nf90_double, o%var_tend), 'def avg_t_end')
      call check_nc(nf90_def_var(o%ncid, 'avg_n_samples', nf90_int, o%var_nsamp), 'def avg_n_samples')
    end if

    plist = ''
    do g = 1, o%n_patches
      plist = trim(plist)//merge(',', ' ', g > 1)//trim(o%patch_names(g))
    end do
    call check_nc(nf90_put_att(o%ncid, nf90_global, 'sampler_kind', 'wall'), 'att kind')
    call check_nc(nf90_put_att(o%ncid, nf90_global, 'sampler_name', trim(o%def%name)), 'att name')
    call check_nc(nf90_put_att(o%ncid, nf90_global, 'patches', trim(adjustl(plist))), 'att patches')
    call check_nc(nf90_put_att(o%ncid, nf90_global, 'tau_convention', &
                  'kinematic stress exerted by the fluid on the wall [m2/s2]'), 'att convention')
    if (o%n_vec > 1) then
      call check_nc(nf90_put_att(o%ncid, nf90_global, 'proxy_law', trim(o%def%proxy_law)), 'att law')
      call check_nc(nf90_put_att(o%ncid, nf90_global, 'proxy_height', o%def%proxy_height), 'att h')
      call check_nc(nf90_put_att(o%ncid, nf90_global, 'proxy_kappa', o%def%proxy_kappa), 'att kappa')
      call check_nc(nf90_put_att(o%ncid, nf90_global, 'proxy_B', o%def%proxy_B), 'att B')
      call check_nc(nf90_put_att(o%ncid, nf90_global, 'proxy_z0', o%def%proxy_z0), 'att z0')
    end if
    call check_nc(nf90_enddef(o%ncid), 'enddef')

    if (o%n_global > 0) then
      call check_nc(nf90_put_var(o%ncid, var_c, o%static_g(1:3, :)), 'put coords')
      call check_nc(nf90_put_var(o%ncid, var_n, o%static_g(4:6, :)), 'put normal')
      call check_nc(nf90_put_var(o%ncid, var_a, o%static_g(7, :)), 'put area')
      call check_nc(nf90_put_var(o%ncid, var_p, nint(o%static_g(8, :))), 'put patch')
      if (o%n_vec > 1) call check_nc(nf90_put_var(o%ncid, var_y, o%static_g(9, :)), 'put probe_cell_y')
    end if
    o%records = 0
  end subroutine open_output

  !> Continue an existing file of the same layout; .false. if missing or different.
  logical function reopen_output(o, fname, restart_time) result(ok)
    type(WallSampleObject), intent(inout) :: o
    character(len=*),       intent(in)    :: fname
    real(rp),               intent(in)    :: restart_time

    integer(ip) :: ncid, dimid, n_face, n_rec, keep, stat, g
    real(rp), allocatable :: times(:)
    logical :: exists
    character(len=16) :: tag(2)

    ok = .false.
    inquire(file=fname, exist=exists)
    if (.not. exists) return
    if (nf90_open(fname, nf90_write, ncid) /= nf90_noerr) return
    tag = [character(len=16) :: 'tau_w', 'tau_proxy']
    stat = nf90_inq_dimid(ncid, 'face', dimid)
    if (stat == nf90_noerr) stat = nf90_inquire_dimension(ncid, dimid, len=n_face)
    if (stat == nf90_noerr) stat = nf90_inq_dimid(ncid, 'time', dimid)
    if (stat == nf90_noerr) stat = nf90_inquire_dimension(ncid, dimid, len=n_rec)
    if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'time', o%var_time)
    if (o%def%write_instantaneous) then
      if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'tau_w', o%var_tau)
      if (o%n_vec > 1 .and. stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'tau_proxy', o%var_proxy)
    end if
    if (o%def%stats_frequency > 0) then
      do g = 1, o%n_vec
        if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, trim(tag(g))//'_mean', o%var_mean(g))
        if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, trim(tag(g))//'_sqmean', o%var_sq(g))
        if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, trim(tag(g))//'_mag_mean', o%var_mag(g))
      end do
      if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'avg_weight', o%var_wsum)
      if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'avg_t_start', o%var_tstart)
      if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'avg_t_end', o%var_tend)
      if (stat == nf90_noerr) stat = nf90_inq_varid(ncid, 'avg_n_samples', o%var_nsamp)
    end if
    if (stat /= nf90_noerr .or. n_face /= max(1_ip, o%n_global)) then
      write(*, '(A)') ' Wall sampling: cannot continue '//fname//' (different layout); starting a new file.'
      stat = nf90_close(ncid)
      return
    end if

    keep = n_rec
    if (n_rec > 0) then
      allocate(times(n_rec))
      call check_nc(nf90_get_var(ncid, o%var_time, times, start=[1], count=[n_rec]), 'get time')
      ! Records are in time order; the tolerance absorbs the sample written exactly at the checkpoint.
      do while (keep > 0)
        if (times(keep) <= restart_time + 1.0e-9_rp * max(abs(restart_time), 1.0_rp)) exit
        keep = keep - 1
      end do
    end if
    if (keep < n_rec) write(*, '(A,I0,A)') ' Wall sampling: dropping ', n_rec - keep, ' record(s) after the restart in '//fname
    o%ncid = ncid
    o%records = keep
    ok = .true.
  end function reopen_output

  !> Gather (ncomp, n_local) arrays from all ranks to root in rank order.
  subroutine gather_raw(ws, o, loc, glob)
    type(WallSamplingCollector), intent(in) :: ws
    type(WallSampleObject),      intent(in) :: o
    real(rp),                    intent(in) :: loc(:,:)
    real(rp), allocatable,       intent(out) :: glob(:,:)

    integer(ip) :: nc, ierr
    real(rp) :: dummy(1)

    nc = size(loc, 1)
    if (ws%rank == 0) then
      allocate(glob(nc, o%n_global))
      call MPI_Gatherv(loc, nc * o%n_local, MPI_DOUBLE_PRECISION, glob, nc * o%counts, nc * o%displs, &
                       MPI_DOUBLE_PRECISION, 0, ws%comm, ierr)
    else
      call MPI_Gatherv(loc, nc * o%n_local, MPI_DOUBLE_PRECISION, dummy, nc * o%counts, nc * o%displs, &
                       MPI_DOUBLE_PRECISION, 0, ws%comm, ierr)
    end if
  end subroutine gather_raw

  !> Gather to root and permute into the global sorted face order.
  subroutine gather_sorted(ws, o, loc, glob)
    type(WallSamplingCollector), intent(in) :: ws
    type(WallSampleObject),      intent(in) :: o
    real(rp),                    intent(in) :: loc(:,:)
    real(rp), allocatable,       intent(out) :: glob(:,:)

    real(rp), allocatable :: raw(:,:)
    integer(ip) :: j

    call gather_raw(ws, o, loc, raw)
    if (ws%rank /= 0) return
    allocate(glob(size(loc, 1), o%n_global))
    do j = 1, o%n_global
      glob(:, j) = raw(:, o%perm(j))
    end do
  end subroutine gather_sorted

  !> Inverse of gather_sorted: root's sorted array back to the owning ranks.
  subroutine scatter_sorted(ws, o, glob, loc)
    type(WallSamplingCollector), intent(in)    :: ws
    type(WallSampleObject),      intent(in)    :: o
    real(rp), allocatable,       intent(in)    :: glob(:,:)
    real(rp),                    intent(inout) :: loc(:,:)

    real(rp), allocatable :: raw(:,:)
    real(rp) :: dummy(1)
    integer(ip) :: nc, j, ierr

    nc = size(loc, 1)
    if (ws%rank == 0) then
      allocate(raw(nc, o%n_global))
      do j = 1, o%n_global
        raw(:, o%perm(j)) = glob(:, j)
      end do
      call MPI_Scatterv(raw, nc * o%counts, nc * o%displs, MPI_DOUBLE_PRECISION, loc, nc * o%n_local, &
                        MPI_DOUBLE_PRECISION, 0, ws%comm, ierr)
    else
      call MPI_Scatterv(dummy, nc * o%counts, nc * o%displs, MPI_DOUBLE_PRECISION, loc, nc * o%n_local, &
                        MPI_DOUBLE_PRECISION, 0, ws%comm, ierr)
    end if
  end subroutine scatter_sorted

  !> Stable merge sort of key columns, lexicographic over the key rows.
  subroutine sort_keys(keys, perm)
    real(rp),    intent(in)  :: keys(:,:)
    integer(ip), intent(out) :: perm(:)

    integer(ip), allocatable :: tmp(:)
    integer(ip) :: n, width, lo, mid, hi, i, j, k

    n = size(perm)
    do i = 1, n
      perm(i) = i
    end do
    allocate(tmp(n))
    width = 1
    do while (width < n)
      lo = 1
      do while (lo <= n)
        mid = min(lo + width - 1, n)
        hi = min(lo + 2 * width - 1, n)
        i = lo; j = mid + 1; k = lo
        do while (i <= mid .and. j <= hi)
          if (key_le(keys(:, perm(i)), keys(:, perm(j)))) then
            tmp(k) = perm(i); i = i + 1
          else
            tmp(k) = perm(j); j = j + 1
          end if
          k = k + 1
        end do
        do while (i <= mid)
          tmp(k) = perm(i); i = i + 1; k = k + 1
        end do
        do while (j <= hi)
          tmp(k) = perm(j); j = j + 1; k = k + 1
        end do
        lo = lo + 2 * width
      end do
      perm = tmp
      width = 2 * width
    end do
  end subroutine sort_keys

  pure logical function key_le(a, b) result(le)
    real(rp), intent(in) :: a(:), b(:)
    integer(ip) :: i
    le = .true.
    do i = 1, size(a)
      if (a(i) < b(i)) return
      if (a(i) > b(i)) then
        le = .false.
        return
      end if
    end do
  end function key_le

  logical function stats_due(o, step) result(due)
    type(WallSampleObject), intent(in) :: o
    integer(ip),            intent(in) :: step
    due = .false.
    if (o%def%stats_frequency > 0) due = (mod(step, o%def%stats_frequency) == 0)
  end function stats_due

  logical function write_due(o, step) result(due)
    type(WallSampleObject), intent(in) :: o
    integer(ip),            intent(in) :: step
    due = .false.
    if (o%def%write_frequency > 0) due = (mod(step, o%def%write_frequency) == 0)
  end function write_due

  function sidecar_name(dir, name, step) result(fname)
    character(len=*), intent(in) :: dir, name
    integer(ip),      intent(in) :: step
    character(len=512) :: fname
    character(len=16)  :: step_str
    write(step_str, '(I0)') step
    fname = trim(dir)//'/sampling_wall_'//trim(name)//'_'//trim(step_str)//'.nc'
  end function sidecar_name

  !> Split a comma- or space-separated list of names.
  subroutine split_names(list, names, n)
    character(len=*),   intent(in)  :: list
    character(len=128), intent(out) :: names(:)
    integer(ip),        intent(out) :: n

    integer(ip) :: i, start
    character(len=len(list)+1) :: s

    s = trim(list)//','
    n = 0
    names = ''
    start = 1
    do i = 1, len_trim(s)
      if (s(i:i) /= ',' .and. s(i:i) /= ' ') cycle
      if (i > start .and. n < size(names)) then
        n = n + 1
        names(n) = s(start:i-1)
      end if
      start = i + 1
    end do
  end subroutine split_names

  pure function lower(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    integer :: i, c
    t = s
    do i = 1, len(s)
      c = iachar(t(i:i))
      if (c >= 65 .and. c <= 90) t(i:i) = achar(c + 32)
    end do
  end function lower

  subroutine check_nc(status, where)
    integer(ip),      intent(in) :: status
    character(len=*), intent(in) :: where
    if (status /= nf90_noerr) then
      write(*, '(A,1X,A,1X,A)') 'ERROR(NetCDF):', trim(where), trim(nf90_strerror(status))
      error stop 'NetCDF failure in wall sampling'
    end if
  end subroutine check_nc

end module mod_wall_sampling
