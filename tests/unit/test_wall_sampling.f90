! SPDX-FileCopyrightText: 2026 DOPAMINE contributors
! SPDX-License-Identifier: AGPL-3.0-only
!> Wall shear sampling on a skewed gmsh box (argument 1): flux parity, linear exactness, wall laws, weights.
program test_wall_sampling
  use mod_kinds
  use mod_parameters
  use mod_mesh, only: Mesh
  use mod_gmsh_reader, only: gmsh_read
  use mod_viscous, only: viscous_rhs_vector
  use mod_wall_sampling
  use mpi_f08
  implicit none

  type(Mesh) :: msh
  character(len=512) :: arg
  integer(ip) :: nc, nbnd, n_int, c, f, p, ierr, nfail, law, i
  real(rp), allocatable :: U(:,:), nu_sgs(:), grad_U(:,:,:), U_bnd(:,:), tau_bnd(:,:), rhs(:,:)
  real(rp), allocatable :: acc(:,:), vals(:,:)
  real(rp) :: G(3,3), s(3), tot_cells(3), tot_faces(3), err, nrm(3), want(3), tau(3)
  real(rp) :: u_tau, u_t, h, yplus, uplus, w(3), f_s(3), mean_want
  real(rp), parameter :: NU_MOL = 1.5e-5_rp
  real(rp), parameter :: UTAU_SET(3) = [0.002_rp, 0.05_rp, 0.4_rp]

  call MPI_Init(ierr)
  nfail = 0
  call get_command_argument(1, arg)
  call gmsh_read(trim(arg), msh)
  call msh%compute_geometry()
  do p = 1, msh%n_patches
    msh%patches(p)%bc_id = BC_WALL_NOSLIP
  end do
  call msh%build_soa_mirror()
  nc = msh%n_cells;  n_int = msh%n_int_faces;  nbnd = msh%n_bnd_faces
  allocate(U(3, nc), nu_sgs(nc), grad_U(3, 3, nc), U_bnd(3, nbnd), tau_bnd(3, nbnd), rhs(3, nc))
  tau_bnd = 0.0_rp

  ! (a) Parity: interior fluxes telescope, so sum_c V_c rhs_c equals the summed boundary tractions.
  do c = 1, nc
    U(:, c) = [sin(3.0_rp * c), cos(1.7_rp * c), sin(0.37_rp * c * c)]
    nu_sgs(c) = 1.0e-3_rp * (1.0_rp + sin(0.9_rp * c))
    do i = 1, 3
      grad_U(:, i, c) = [cos(0.3_rp * c * i), sin(1.1_rp * c + i), cos(2.3_rp * c - i)]
    end do
  end do
  do f = 1, nbnd
    U_bnd(:, f) = [0.1_rp * sin(real(f, rp)), 0.0_rp, 0.2_rp * cos(real(f, rp))]
  end do
  call viscous_rhs_vector(U, NU_MOL, nu_sgs, grad_U, msh, rhs, U_bnd=U_bnd)
  tot_cells = 0.0_rp
  do c = 1, nc
    tot_cells = tot_cells + rhs(:, c) * msh%cells(c)%volume
  end do
  tot_faces = 0.0_rp
  do f = n_int + 1, n_int + nbnd
    tot_faces = tot_faces + wall_face_traction(msh, f, NU_MOL, U, nu_sgs, grad_U, U_bnd, tau_bnd) * msh%faces(f)%area
  end do
  call check('flux parity', maxval(abs(tot_cells - tot_faces)) / maxval(abs(tot_faces)), 1.0e-12_rp)

  ! (b) Linear field U = G x: traction is nu (G + G^T) n on every (skewed) wall face.
  G = reshape([0.3_rp, -1.2_rp, 0.7_rp, 2.0_rp, 0.1_rp, -0.4_rp, 0.5_rp, 0.9_rp, -0.2_rp], [3, 3])
  nu_sgs = 0.0_rp
  do c = 1, nc
    U(:, c) = matmul(G, msh%cells(c)%centroid)
    do i = 1, 3
      grad_U(:, i, c) = G(i, :)
    end do
  end do
  err = 0.0_rp
  do f = n_int + 1, n_int + nbnd
    U_bnd(:, f - n_int) = matmul(G, msh%faces(f)%centre)
    nrm = msh%faces(f)%normal
    want = NU_MOL * matmul(G + transpose(G), nrm)
    s = wall_face_traction(msh, f, NU_MOL, U, nu_sgs, grad_U, U_bnd, tau_bnd)
    err = max(err, maxval(abs(s - want)))
  end do
  call check('linear exactness', err / (NU_MOL * maxval(abs(G))), 1.0e-10_rp)

  ! Couette U = (gamma y, 0, 0): stress on the y = 0 wall is nu gamma x along the flow.
  tau = wall_face_tau(-NU_MOL * [2.0_rp, 0.0_rp, 0.0_rp], [0.0_rp, -1.0_rp, 0.0_rp])
  call check('couette sign', maxval(abs(tau - NU_MOL * [2.0_rp, 0.0_rp, 0.0_rp])) / NU_MOL, 1.0e-14_rp)

  ! (c) Wall-law round trip: build u_t from a known u_tau, then invert.
  h = 0.05_rp
  do law = LAW_LOG, LAW_REICHARDT
    do i = 1, 3
      u_tau = UTAU_SET(i)
      yplus = u_tau * h / NU_MOL
      select case (law)
      case (LAW_LOG)
        uplus = log(yplus) / 0.4_rp + 5.0_rp
      case (LAW_ROUGH)
        uplus = log(h / 1.0e-3_rp) / 0.4_rp
      case default
        uplus = reichardt(yplus, 0.4_rp, 5.0_rp)
      end select
      u_t = u_tau * uplus
      err = abs(wall_law_utau(law, u_t, h, NU_MOL, 0.4_rp, 5.0_rp, 1.0e-3_rp) - u_tau) / u_tau
      call check('wall law round trip', err, 1.0e-10_rp)
    end do
  end do

  ! (d) Time weights: a sample held over uneven intervals averages to sum(w f)/sum(w).
  allocate(acc(7, 1), vals(3, 1))
  acc = 0.0_rp
  w = [0.1_rp, 0.35_rp, 0.05_rp]
  f_s = [1.0_rp, -2.0_rp, 4.0_rp]
  do i = 1, 3
    vals(:, 1) = [f_s(i), 0.0_rp, 0.0_rp]
    call wall_stats_accumulate(acc, vals, w(i))
  end do
  mean_want = sum(w * f_s) / sum(w)
  call check('weighted mean', abs(acc(1, 1) / sum(w) - mean_want), 1.0e-14_rp)
  call check('weighted mean square', abs(acc(4, 1) / sum(w) - sum(w * f_s**2) / sum(w)), 1.0e-14_rp)
  call check('weighted mean magnitude', abs(acc(7, 1) / sum(w) - sum(w * abs(f_s)) / sum(w)), 1.0e-14_rp)

  if (nfail > 0) error stop 'test_wall_sampling FAILED'
  print *, 'test_wall_sampling PASSED'
  call MPI_Finalize(ierr)

contains

  pure real(rp) function reichardt(yp, kappa, B) result(up)
    real(rp), intent(in) :: yp, kappa, B
    real(rp) :: c_buf
    c_buf = B - log(kappa) / kappa
    up = log(1.0_rp + kappa * yp) / kappa &
       + c_buf * (1.0_rp - exp(-yp / 11.0_rp) - yp / 11.0_rp * exp(-0.33_rp * yp))
  end function reichardt

  subroutine check(name, got, tol)
    character(len=*), intent(in) :: name
    real(rp), intent(in) :: got, tol
    if (.not. (got <= tol)) then
      nfail = nfail + 1
      print '(A,A,2ES14.6)', 'FAIL ', name, got, tol
    else
      print '(A,A,ES12.4)', 'ok   ', name, got
    end if
  end subroutine check

end program test_wall_sampling
