submodule (cz3d_app_mod) cz3d_hevi_smod
  ! si_operator = 'exact': the radial semi-implicit step with the code's own
  ! radial wave operator (Harned-Kerner form; see si_operator in
  ! cz3d_params_mod). Every RK stage's velocity tendency X (after
  ! boris_apply) of the cells in the implicit range becomes x with
  !
  !   (M - theta^2 dt^2 A J) x = M X,      theta = 1/si_cfl,
  !
  ! per column, the 3 velocity components of every cell coupled:
  !   J: v -> (rho1, B_theta, B_phi) per unit time through the radial terms
  !      of rhs (hv_map1):  d rho1  = -D(r^2 rho v_r)/r^2 [/xi^2, hotta2012]
  !                         d B_th  = -D(r E_phi)/r,  E_phi = v_r B_th - v_th B_r
  !                         d B_ph  =  D(r E_th)/r,   E_th  = v_ph B_r - v_r B_ph
  !   A: (rho1, B_theta, B_phi) -> acceleration (hv_map2):
  !      -D(c^2 rq d rho1)/rho + (dJ x B + J x dB)/(4 pi rho),
  !      dJ_th = -D(r dB_ph)/r, dJ_ph = D(r dB_th)/r (the radial part);
  !      J x dB only with si_exact_jxdb (else it stays in the explicit
  !      tendency alone)
  !   D: rhs's radial derivative (ddr_block: 5 points, 4th order), zero
  !      outside the range; M = I + x (I - b b), the Boris inertia (x = 0
  !      without va_boris).
  ! Coefficients (rho, c^2 rq, B, J, x) from the stage-1 state (hv_B: si_coeff,
  ! rhs_mhd). The two cells at each end of the range keep x = X (explicit, as
  ! the brake). A J couples cells up to 4 apart: the matrix is banded with
  ! half-bandwidth 14 in the interleaved unknowns (3 (n - 1) + c); it is
  ! assembled analytically (hv_assemble_v: the maps' stencils multiplied
  ! out; si_exact_check compares it with probing the maps, hv_assemble) and
  ! solved by banded LU without pivoting, nb(2) columns at once (the inner
  ! loops over the columns: they vectorize) (M dominates the diagonal blocks; the
  ! operator is the stiffness, positive). Steady states do not depend on the
  ! operator (a solve of the tendency).
  implicit none

  integer, parameter :: kb = 14                 ! half-bandwidth (3 * 4 + 2)
  real(dp), save :: hv_fj = 0.0_dp              ! the J x dB term's factor in the operator (si_exact_jxdb)
  ! the LU factors of every local (block column, k) group's nb(2) columns,
  ! from stage 1 (the matrix is the same in all 4 stages: hv_B and dt fixed)
  real(dp), allocatable, save :: hv_LU(:,:,:,:)

contains

  ! ---------------------------------------------------------------- the maps

  ! (rho1, B_theta, B_phi) changes per unit time U(1:3, n) from velocities x(1:3, n)
  ! (r, theta, phi) on m cells: rr radius, dd = 1/(12 dr/dxi), fx the mass
  ! tendency's divisor (xi^2 with rsst hotta2012, else 1), co the cell
  ! coefficients (hv_B's order)
  pure subroutine hv_map1(m, rr, dd, fx, co, x, U)
    integer, intent(in) :: m
    real(dp), intent(in) :: rr(m), dd(m), fx(m), co(m, 9), x(3, m)
    real(dp), intent(out) :: U(3, m)
    real(dp) :: w(-1:m+2, 3)
    integer :: n
    w = 0.0_dp
    do n = 1, m
      w(n, 1) = rr(n)**2*co(n, 1)*x(1, n)
      w(n, 2) = rr(n)*(co(n, 4)*x(1, n) - co(n, 3)*x(2, n))         ! r E_phi
      w(n, 3) = rr(n)*(co(n, 3)*x(3, n) - co(n, 5)*x(1, n))         ! r E_theta
    end do
    do n = 1, m
      U(1, n) = -d5(w(:, 1), n)/(rr(n)**2*fx(n))
      U(2, n) = -d5(w(:, 2), n)/rr(n)
      U(3, n) = d5(w(:, 3), n)/rr(n)
    end do
  contains
    pure real(dp) function d5(f, n)
      real(dp), intent(in) :: f(-1:)
      integer, intent(in) :: n
      d5 = dd(n)*(f(n-2) - 8.0_dp*f(n-1) + 8.0_dp*f(n+1) - f(n+2))
    end function d5
  end subroutine hv_map1

  ! the acceleration a(1:3, n) (unreduced: before the Boris inertia) from the
  ! changes U(1:3, n) of (rho1, B_theta, B_phi)
  pure subroutine hv_map2(m, rr, dd, co, U, a, fjx)
    integer, intent(in) :: m
    real(dp), intent(in) :: rr(m), dd(m), co(m, 9), U(3, m)
    real(dp), intent(in), optional :: fjx
    real(dp) :: fj
    real(dp), intent(out) :: a(3, m)
    real(dp) :: w(-1:m+2, 3), djt, djp, q
    integer :: n
    fj = 1.0_dp
    if (present(fjx)) fj = fjx
    w = 0.0_dp
    do n = 1, m
      w(n, 1) = co(n, 2)*U(1, n)                                     ! d p1
      w(n, 2) = rr(n)*U(2, n)                                        ! r d B_theta
      w(n, 3) = rr(n)*U(3, n)                                        ! r d B_phi
    end do
    do n = 1, m
      djt = -d5(w(:, 3), n)/rr(n)
      djp = d5(w(:, 2), n)/rr(n)
      q = 1.0_dp/(four_pi*co(n, 1))
      a(1, n) = -d5(w(:, 1), n)/co(n, 1) &
          + q*(djt*co(n, 5) - djp*co(n, 4) + fj*(co(n, 7)*U(3, n) - co(n, 8)*U(2, n)))
      a(2, n) = q*(djp*co(n, 3) - fj*co(n, 6)*U(3, n))
      a(3, n) = q*(-djt*co(n, 3) + fj*co(n, 6)*U(2, n))
    end do
  contains
    pure real(dp) function d5(f, n)
      real(dp), intent(in) :: f(-1:)
      integer, intent(in) :: n
      d5 = dd(n)*(f(n-2) - 8.0_dp*f(n-1) + 8.0_dp*f(n+1) - f(n+2))
    end function d5
  end subroutine hv_map2

  ! the Boris inertia applied to a vector: M y = y + x (y - (y.b) b)
  pure function boris_m(co, y) result(z)
    real(dp), intent(in) :: co(9), y(3)
    real(dp) :: z(3), bb, yb
    bb = sum(co(3:5)**2)
    z = y
    if (co(9) <= 0.0_dp .or. bb <= 0.0_dp) return
    yb = dot_product(y, co(3:5))/bb
    z = y + co(9)*(y - yb*co(3:5))
  end function boris_m

  ! ---------------------------------------------------------------- one column

  ! The column's band matrix W(row, offset) (row 3 (n - 1) + c, entry at
  ! column row + offset): rows of the end cells (n <= 2, n > m - 2) the
  ! identity, the others M - s A J, s = theta^2 dt^2
  pure subroutine hv_assemble(m, rr, dd, fx, co, s, W)
    integer, intent(in) :: m
    real(dp), intent(in) :: rr(m), dd(m), fx(m), co(m, 9), s
    real(dp), intent(out) :: W(3*m, -kb:kb)
    real(dp) :: x(3, m), U(3, m), a(3, m), e(3)
    integer :: col, c, n, mm, row, cc, nn
    W = 0.0_dp
    do col = 0, 8
      do c = 1, 3
        x = 0.0_dp
        do mm = 1 + col, m, 9
          x(c, mm) = 1.0_dp
        end do
        call hv_map1(m, rr, dd, fx, co, x, U)
        call hv_map2(m, rr, dd, co, U, a, hv_fj)
        do n = 3, m - 2
          ! the probed cell that reaches row cell n: mm = n + o, |o| <= 4, mm = col + 1 (mod 9)
          mm = n - 4 + modulo(col + 1 - (n - 4), 9)
          if (mm > n + 4 .or. mm < 1 .or. mm > m) cycle
          do cc = 1, 3
            row = 3*(n - 1) + cc
            W(row, 3*(mm - 1) + c - row) = -s*a(cc, n)
          end do
        end do
      end do
    end do
    do n = 1, m
      do c = 1, 3
        row = 3*(n - 1) + c
        if (n <= 2 .or. n > m - 2) then
          W(row, :) = 0.0_dp
          W(row, 0) = 1.0_dp
          cycle
        end if
        e = 0.0_dp;  e(c) = 1.0_dp
        e = boris_m(co(n, :), e)                       ! (column c of M_n)
        do cc = 1, 3
          nn = 3*(n - 1) + cc
          W(nn, row - nn) = W(nn, row - nn) + e(cc)
        end do
      end do
    end do
  end subroutine hv_assemble

  ! in-place banded LU (no pivoting) and the solve of W y = b (b overwritten by y)
  pure subroutine band_lu(nn, W)
    integer, intent(in) :: nn
    real(dp), intent(inout) :: W(nn, -kb:kb)
    integer :: k, i, j
    real(dp) :: l
    do k = 1, nn
      do i = k + 1, min(nn, k + kb)
        l = W(i, k - i)/W(k, 0)
        W(i, k - i) = l
        do j = k + 1, min(nn, k + kb)
          W(i, j - i) = W(i, j - i) - l*W(k, j - k)
        end do
      end do
    end do
  end subroutine band_lu

  pure subroutine band_solve(nn, W, b)
    integer, intent(in) :: nn
    real(dp), intent(in) :: W(nn, -kb:kb)
    real(dp), intent(inout) :: b(nn)
    integer :: i, k
    do i = 2, nn
      do k = max(1, i - kb), i - 1
        b(i) = b(i) - W(i, k - i)*b(k)
      end do
    end do
    do i = nn, 1, -1
      do k = i + 1, min(nn, i + kb)
        b(i) = b(i) - W(i, k - i)*b(k)
      end do
      b(i) = b(i)/W(i, 0)
    end do
  end subroutine band_solve

  ! ---------------------------------------------------------------- nj columns at once

  ! The band matrices of nj columns, W(l, row, offset) as in hv_assemble, from
  ! the maps' stencils multiplied out: U(p) = sum_o' G(p, o') x(p + o'),
  ! a(n) = sum_o H(n, o) U(n + o) (o, o' in -2..2; G(p, 0) = 0, H(n, 0) the
  ! J x dB term), so the block (n, n + t) of A J is sum_o H(n, o) G(n + o, t - o).
  ! G = dd_p d_o' [-r^2 rho/(r_p^2 fx_p), 0, 0; -r B_t/r_p, r B_r/r_p, 0;
  ! -r B_p/r_p, 0, r B_r/r_p] at cell p + o'; H(n, o) = dd_n d_o [-c^2rq_p/rho_n,
  ! -q e B_t, -q e B_p; 0, q e B_r, 0; 0, 0, q e B_r] (p = n + o, e = r_p/r_n,
  ! q = 1/(4 pi rho_n)); H(n, 0) = fj q [0, -J_p, J_t; 0, 0, -J_r; 0, J_r, 0].
  ! Cells outside 1..m: zero (the maps' padding)
  pure subroutine hv_assemble_v(nj, m, rr, dd, fx, co, s, W)
    integer, intent(in) :: nj, m
    real(dp), intent(in) :: rr(m), dd(m), fx(m), co(nj, m, 9), s
    real(dp), intent(out) :: W(nj, 3*m, -kb:kb)
    real(dp), parameter :: dc(-2:2) = [1.0_dp, -8.0_dp, 0.0_dp, 8.0_dp, -1.0_dp]
    real(dp) :: H(nj, 3, 3), HG(nj, 3, 3), qn(nj), bb(nj), mx(nj, 3, 3)
    ! G(p, o') once per cell: Gs(:, 1..4, o', p) = G11, G21, G22 (= G33), G31
    real(dp) :: Gs(nj, 4, -2:2, m)
    real(dp) :: hc, e, f
    integer :: n, o, p, op, q, t, c, cc, row, off
    W = 0.0_dp
    Gs = 0.0_dp
    do p = 1, m
      do op = -2, 2
        q = p + op
        if (op == 0 .or. q < 1 .or. q > m) cycle
        f = dd(p)*dc(op)
        Gs(:, 1, op, p) = -f*rr(q)**2*co(:, q, 1)/(rr(p)**2*fx(p))
        Gs(:, 2, op, p) = -f*rr(q)*co(:, q, 4)/rr(p)
        Gs(:, 3, op, p) = f*rr(q)*co(:, q, 3)/rr(p)
        Gs(:, 4, op, p) = -f*rr(q)*co(:, q, 5)/rr(p)
      end do
    end do
    do n = 3, m - 2
      qn = 1.0_dp/(four_pi*co(:, n, 1))
      do o = -2, 2
        p = n + o
        if (p < 1 .or. p > m) cycle
        H = 0.0_dp
        if (o == 0) then
          if (hv_fj == 0.0_dp) cycle
          H(:, 1, 2) = -hv_fj*qn*co(:, n, 8)
          H(:, 1, 3) = hv_fj*qn*co(:, n, 7)
          H(:, 2, 3) = -hv_fj*qn*co(:, n, 6)
          H(:, 3, 2) = hv_fj*qn*co(:, n, 6)
        else
          hc = dd(n)*dc(o)
          e = rr(p)/rr(n)
          H(:, 1, 1) = -hc*co(:, p, 2)/co(:, n, 1)
          H(:, 1, 2) = -hc*e*qn*co(:, n, 4)
          H(:, 1, 3) = -hc*e*qn*co(:, n, 5)
          H(:, 2, 2) = hc*e*qn*co(:, n, 3)
          H(:, 3, 3) = hc*e*qn*co(:, n, 3)
        end if
        do op = -2, 2
          if (op == 0) cycle
          q = p + op
          if (q < 1 .or. q > m) cycle
          t = o + op
          do cc = 1, 3
            HG(:, cc, 1) = H(:, cc, 1)*Gs(:, 1, op, p) + H(:, cc, 2)*Gs(:, 2, op, p) + H(:, cc, 3)*Gs(:, 4, op, p)
            HG(:, cc, 2) = H(:, cc, 2)*Gs(:, 3, op, p)
            HG(:, cc, 3) = H(:, cc, 3)*Gs(:, 3, op, p)
          end do
          do cc = 1, 3
            row = 3*(n - 1) + cc
            do c = 1, 3
              off = 3*t + c - cc
              W(:, row, off) = W(:, row, off) - s*HG(:, cc, c)
            end do
          end do
        end do
      end do
      ! M_n = I + x (I - b b/|b|^2)
      bb = co(:, n, 3)**2 + co(:, n, 4)**2 + co(:, n, 5)**2
      do cc = 1, 3
        do c = 1, 3
          mx(:, cc, c) = 0.0_dp
          where (co(:, n, 9) > 0.0_dp .and. bb > 0.0_dp) &
              mx(:, cc, c) = co(:, n, 9)*(merge(1.0_dp, 0.0_dp, c == cc) - co(:, n, 2+cc)*co(:, n, 2+c)/bb)
          if (c == cc) mx(:, cc, c) = mx(:, cc, c) + 1.0_dp
          row = 3*(n - 1) + cc
          W(:, row, c - cc) = W(:, row, c - cc) + mx(:, cc, c)
        end do
      end do
    end do
    do n = 1, m
      if (n > 2 .and. n <= m - 2) cycle
      do c = 1, 3
        row = 3*(n - 1) + c
        W(:, row, 0) = 1.0_dp
      end do
    end do
  end subroutine hv_assemble_v

  ! band_lu and band_solve on nj columns at once
  pure subroutine band_lu_v(nj, nn, W)
    integer, intent(in) :: nj, nn
    real(dp), intent(inout) :: W(nj, nn, -kb:kb)
    integer :: k, i, j
    real(dp) :: l(nj), piv(nj)
    do k = 1, nn
      piv = 1.0_dp/W(:, k, 0)
      do i = k + 1, min(nn, k + kb)
        l = W(:, i, k - i)*piv
        W(:, i, k - i) = l
        do j = k + 1, min(nn, k + kb)
          W(:, i, j - i) = W(:, i, j - i) - l*W(:, k, j - k)
        end do
      end do
      W(:, k, 0) = piv                    ! (stored inverted for the solve)
    end do
  end subroutine band_lu_v

  pure subroutine band_solve_v(nj, nn, W, b)
    integer, intent(in) :: nj, nn
    real(dp), intent(in) :: W(nj, nn, -kb:kb)
    real(dp), intent(inout) :: b(nj, nn)
    integer :: i, k
    do i = 2, nn
      do k = max(1, i - kb), i - 1
        b(:, i) = b(:, i) - W(:, i, k - i)*b(:, k)
      end do
    end do
    do i = nn, 1, -1
      do k = i + 1, min(nn, i + kb)
        b(:, i) = b(:, i) - W(:, i, k - i)*b(:, k)
      end do
      b(:, i) = b(:, i)*W(:, i, 0)
    end do
  end subroutine band_solve_v

  ! ---------------------------------------------------------------- the solves

  ! siR_B's v_r, v_theta, v_phi of every local column's range through the
  ! operator: per block column c and k, the nb(2) columns j at once.
  ! refactor (stage 1): assemble and factor, kept in hv_LU; else reuse them
  module subroutine hevi_column_solve(refactor)
    logical, intent(in) :: refactor
    integer :: c, q, i, j, k, m, nk, n, g, ib, row, nj, ig
    real(dp), allocatable :: rr(:), dd(:), fx(:), co(:,:,:), b(:,:), b0(:), X(:,:), U(:,:), a(:,:)
    real(dp), allocatable :: co1(:,:), W1(:,:)
    real(dp) :: s, res, bmax, y(3)
    logical, save :: checked = .false.
    hv_fj = merge(1.0_dp, 0.0_dp, si_exact_jxdb)
    nk = si_kb1 - si_kb0 + 1
    m = nk*nb(1)
    nj = nb(2)
    allocate(rr(m), dd(m), fx(m), co(nj, m, 9), b(nj, 3*m))
    if (allocated(hv_LU)) then
      if (size(hv_LU, 2) /= 3*m .or. size(hv_LU, 4) < si_ncol*nb(3)) deallocate(hv_LU)
    end if
    if (.not. allocated(hv_LU)) then
      if (.not. refactor) call arbor_abort('hevi_column_solve: no factors (the first call must be stage 1)')
      allocate(hv_LU(nj, 3*m, -kb:kb, max(1, si_ncol*nb(3))))
    end if
    call cz_unbind()                                   ! (the global radial arrays)
    do n = 1, m
      g = si_i0 - 1 + n
      rr(n) = r_c(g)
      dd(n) = 1.0_dp/(12.0_dp*drdxi_c(g))
      fx(n) = 1.0_dp
      if (rsst_h2012) fx(n) = xi(g)**2
    end do
    s = (dt_now/si_cfl)**2
    do c = 1, si_ncol
      do k = 1, nb(3)
        do q = 1, nk
          ib = si_cb(q, c)
          do i = 1, nb(1)
            n = (q - 1)*nb(1) + i
            do g = 1, 9
              co(:, n, g) = hv_B(i, 1:nj, k, g, ib)
            end do
            do g = 1, 3
              b(:, 3*(n-1) + g) = siR_B(i, 1:nj, k, vr_ + g - 1, ib)
            end do
          end do
        end do
        ig = (c - 1)*nb(3) + k
        if (refactor) call hv_assemble_v(nj, m, rr, dd, fx, co, s, hv_LU(:, :, :, ig))
        ! si_exact_check: the first column's matrix against probing the maps
        if (si_exact_check .and. .not. checked) then
          allocate(co1(m, 9), W1(3*m, -kb:kb))
          co1 = co(1, :, :)
          call hv_assemble(m, rr, dd, fx, co1, s, W1)
          write(*, '(A,ES10.3,A,ES10.3)') 'HVCHK assembly: max |analytic - probed| ', &
              maxval(abs(hv_LU(1, :, :, ig) - W1)), ' of max entry ', maxval(abs(W1))
          deallocate(W1)
        end if
        ! b = M X (the end cells: X)
        do n = 3, m - 2
          do j = 1, nj
            b(j, 3*n-2:3*n) = boris_m(co(j, n, :), b(j, 3*n-2:3*n))
          end do
        end do
        if (si_exact_check .and. .not. checked) then
          allocate(b0(3*m));  b0 = b(1, :)
        end if
        if (refactor) call band_lu_v(nj, 3*m, hv_LU(:, :, :, ig))
        call band_solve_v(nj, 3*m, hv_LU(:, :, :, ig), b)
        ! si_exact_check: the first column's residual, matrix-free (the
        ! assembly and the LU against the maps)
        if (si_exact_check .and. .not. checked) then
          checked = .true.
          allocate(X(3, m), U(3, m), a(3, m))
          do n = 1, m
            X(:, n) = b(1, 3*n-2:3*n)
          end do
          call hv_map1(m, rr, dd, fx, co1, X, U)
          call hv_map2(m, rr, dd, co1, U, a, hv_fj)
          res = 0.0_dp;  bmax = maxval(abs(b0))
          do n = 1, m
            if (n <= 2 .or. n > m - 2) then
              res = max(res, maxval(abs(X(:, n) - b0(3*n-2:3*n))))
            else
              y = boris_m(co1(n, :), X(:, n)) - s*a(:, n)
              res = max(res, maxval(abs(y - b0(3*n-2:3*n))))
            end if
          end do
          write(*, '(A,ES10.3,A,ES10.3,A,ES10.3)') 'HVCHK solve: max residual ', res, ' of max rhs ', bmax, &
              '  max |x|/|X| ', maxval(abs(b(1, :)))/max(maxval(abs(b0)), 1.0e-300_dp)
        end if
        do q = 1, nk
          ib = si_cb(q, c)
          do i = 1, nb(1)
            n = (q - 1)*nb(1) + i
            row = 3*(n - 1)
            do g = 1, 3
              siR_B(i, 1:nj, k, vr_ + g - 1, ib) = b(:, row + g)
            end do
          end do
        end do
      end do
    end do
  end subroutine hevi_column_solve

  ! ---------------------------------------------------------------- the check

  ! si_exact_check: on block ib (bound, ghosts filled, si_coeff done; the
  ! first block of this rank holding the cell nearest 1500 km), in its middle
  ! column: the maps' response to a unit change at one cell against central
  ! finite differences of rhs (R_CV before boris_apply), at the cell and its
  ! 4 radial neighbours. Mass and induction are linear in v (exact up to
  ! round-off); pressure and Lorentz to O(eps^2). The cell's own diagonal is
  ! skipped for rho1 (gravity, 1/rho: local terms the operator leaves out).
  module subroutine hevi_check(ib)
    integer, intent(in) :: ib
    logical, save :: done = .false.
    real(dp), allocatable :: save_G(:,:,:,:), Rp(:,:), Rm(:,:)
    real(dp) :: rr(nb(1)), dd(nb(1)), fx(nb(1)), co(nb(1), 9), x(3, nb(1)), U(3, nb(1)), a(3, nb(1))
    real(dp) :: eps, fd(3, -2:2), mp(3, -2:2), err, big
    integer :: i0, j0, k0, i, c, o, iv, ivs(3), r
    logical :: ww
    character(len=8) :: nm(3)
    if (done .or. .not. si_in(ib)) return
    i0 = minloc(abs(z_c(1:nb(1)) - 1.5e8_dp), dim=1)
    if (abs(z_c(i0) - 1.5e8_dp) > 2.0_dp*drdxi_c(i0) .and. (i0 == 1 .or. i0 == nb(1))) return
    if (r_off + i0 < si_i0 + 2 .or. r_off + i0 > si_i1 - 2) return
    done = .true.
    i0 = max(3, min(nb(1) - 2, i0))
    j0 = (nb(2) + 1)/2;  k0 = (nb(3) + 1)/2
    ww = want_work;  want_work = .false.
    allocate(save_G(1-ng:nb(1)+ng, 1-ng:nb(2)+ng, 1-ng:nb(3)+ng, size(State_GVB, 4)))
    save_G = State_GVB(:, :, :, :, ib)
    allocate(Rp(nb(1), nv), Rm(nb(1), nv))
    ! the block's coefficients (J now: rhs_mhd stores it only later)
    call curl_block(State_GVB(:, :, :, br_:bp_, ib), ib, J_CV)
    do i = 1, nb(1)
      rr(i) = r_c(i)
      dd(i) = 1.0_dp/(12.0_dp*drdxi_c(i))
      fx(i) = 1.0_dp
      if (rsst_h2012) fx(i) = xi(i)**2
      co(i, :) = hv_B(i, j0, k0, :, ib)
      co(i, 6:8) = J_CV(i, j0, k0, 1:3)
    end do
    write(*, '(A,I6,A,F9.1,A,3ES10.2,A,ES10.2,A,ES10.2)') 'HVCHK cell ', r_off + i0, ' z ', z_c(i0)/1.0e5_dp, &
        ' km  B ', co(i0, 3:5), '  rho ', co(i0, 1), '  dp1/drho1 ', co(i0, 2)
    ! J: v -> (rho1, B_theta, B_phi)
    ivs = [rho1_, bt_, bp_];  nm = ['rho1    ', 'B_theta ', 'B_phi   ']
    do c = 1, 3
      eps = 1.0e3_dp
      call fd_pair(vr_ + c - 1, eps)
      x = 0.0_dp;  x(c, i0) = 1.0_dp
      call hv_map1(nb(1), rr, dd, fx, co, x, U)
      do o = -2, 2
        do iv = 1, 3
          fd(iv, o) = (Rp(i0+o, ivs(iv)) - Rm(i0+o, ivs(iv)))/(2.0_dp*eps)
          mp(iv, o) = U(iv, i0+o)
        end do
      end do
      do iv = 1, 3
        big = maxval(abs(fd(iv, :)))
        err = maxval(abs(fd(iv, :) - mp(iv, :)))
        write(*, '(A,I1,A,A,A,ES10.2,A,5ES11.3,A,5ES11.3)') 'HVCHK J  dv', c, ' -> ', nm(iv), ' rel err ', &
            err/max(big, 1.0e-300_dp), '  fd ', fd(iv, :), '  map ', mp(iv, :)
      end do
    end do
    ! A: (rho1, B_theta, B_phi) -> acceleration
    do c = 1, 3
      if (c == 1) then
        eps = 1.0e-6_dp*co(i0, 1)
      else
        eps = 1.0e-4_dp*(norm2(co(i0, 3:5)) + 1.0_dp)
      end if
      call fd_pair(ivs(c), eps)
      U = 0.0_dp;  U(c, i0) = 1.0_dp
      call hv_map2(nb(1), rr, dd, co, U, a)
      do o = -2, 2
        do iv = 1, 3
          fd(iv, o) = (Rp(i0+o, vr_+iv-1) - Rm(i0+o, vr_+iv-1))/(2.0_dp*eps)
          mp(iv, o) = a(iv, i0+o)
        end do
      end do
      if (c == 1) then
        fd(:, 0) = 0.0_dp;  mp(:, 0) = 0.0_dp
      end if
      do iv = 1, 3
        big = maxval(abs(fd(iv, :)))
        err = maxval(abs(fd(iv, :) - mp(iv, :)))
        write(*, '(A,A,A,I1,A,ES10.2,A,5ES11.3,A,5ES11.3)') 'HVCHK A  d', nm(c), ' -> a', iv, ' rel err ', &
            err/max(big, 1.0e-300_dp), '  fd ', fd(iv, :), '  map ', mp(iv, :)
      end do
    end do
    State_GVB(:, :, :, :, ib) = save_G
    eos_fresh = .false.
    want_work = ww
  contains
    subroutine fd_pair(v, e)
      integer, intent(in) :: v
      real(dp), intent(in) :: e
      do r = 1, 2
        State_GVB(:, :, :, :, ib) = save_G
        State_GVB(i0, j0, k0, v, ib) = save_G(i0, j0, k0, v) + merge(e, -e, r == 1)
        eos_fresh = .false.
        call rhs(ib)
        if (r == 1) then
          Rp = R_CV(:, j0, k0, 1:nv)
        else
          Rm = R_CV(:, j0, k0, 1:nv)
        end if
      end do
      State_GVB(:, :, :, :, ib) = save_G
    end subroutine fd_pair
  end subroutine hevi_check

end submodule cz3d_hevi_smod
