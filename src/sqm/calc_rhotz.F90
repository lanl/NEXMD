#include "dprec.fh"

subroutine calc_rhotz(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, qmmm_struct, state, rhoTZ, calc_Z)
    use qm2_davidson_module, only : qm2_davidson_structure_type
    use qmmm_module, only : qm2_structure, qmmm_mpi_structure
    use cosmo_C, only : cosmo_C_structure
    use qmmm_struct_module, only : qmmm_struct_type
    use qm2_params_module, only : qm2_params_type
    use qmmm_nml_module, only : qmmm_nml_type
    implicit none
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qmmm_mpi_structure), intent(inout) :: qmmm_mpi
    type(cosmo_C_structure), intent(inout) :: cosmo_c_struct
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qm2_davidson_structure_type), intent(inout) :: qm2ds
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    integer, intent(inout) :: state
    logical, intent(in) :: calc_Z
    _REAL_, intent(out) :: rhoTZ(qm2ds%Nb**2)
    _REAL_ :: mode(qm2ds%Nb, qm2ds%Nb)

    qm2ds%mdflag = 0
    if (qmmm_struct%qm_mm_first_call) then
        write (6, *) 'sqm_energy() must be run once before executing this procedure!'
        if (qm2ds%Mx == 0) write (6, *) 'excN must be > 0 to run this procedure!'
        call mexit(6, 1)
    end if
    call getmodef(2*qm2ds%Np*qm2ds%Nh, qm2ds%Mx, qm2ds%Np, qm2ds%Nh, state, qm2ds%v0, mode)
    call calc_rhotz_modes(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, qmmm_struct, &
        mode, mode, state, 0, rhoTZ, calc_Z)
end subroutine calc_rhotz

subroutine calc_rhotz_modes(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, qmmm_struct, &
    mode_i, mode_j, state_i, state_j, rhoTZ, calc_Z)
    use qm2_davidson_module, only : qm2_davidson_structure_type
    use qmmm_module, only : qm2_structure, qmmm_mpi_structure
    use cosmo_C, only : cosmo_C_structure
    use qmmm_struct_module, only : qmmm_struct_type
    use qm2_params_module, only : qm2_params_type
    use qmmm_nml_module, only : qmmm_nml_type
    implicit none
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qmmm_mpi_structure), intent(inout) :: qmmm_mpi
    type(cosmo_C_structure), intent(inout) :: cosmo_c_struct
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qm2_davidson_structure_type), intent(inout) :: qm2ds
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    _REAL_, intent(in) :: mode_i(qm2ds%Nb, qm2ds%Nb), mode_j(qm2ds%Nb, qm2ds%Nb)
    integer, intent(in) :: state_i, state_j
    logical, intent(in) :: calc_Z
    _REAL_, intent(out) :: rhoTZ(qm2ds%Nb**2)
    _REAL_ :: vi(qm2ds%Nb, qm2ds%Nb), vj(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: ao_mode(qm2ds%Nb, qm2ds%Nb), ao_potential(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: scratch(qm2ds%Nb, qm2ds%Nb), work(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: left(qm2ds%Nb, qm2ds%Nb), cross(qm2ds%Nb, qm2ds%Nb), tmp(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: weight
    integer :: n, i, old_mdflag, old_iderivfl, solvent_model_1
    logical :: pair

    ! state_j=0 selects the diagonal response, including its existing solvent terms.
    ! Pair modes are supplied explicitly so phase-followed eigenvectors remain untouched.
    pair = state_j /= 0
    if (pair .and. (qm2ds%idav /= 1 .or. cosmo_c_struct%solvent_model /= 0 .or. cosmo_c_struct%EF /= 0)) then
        write (6, *) 'Pair response requires gas-phase CIS without an external field'
        call mexit(6, 1)
    end if
    if (qmmm_struct%qm_mm_first_call) then
        write (6, *) 'sqm_energy() must be run once before executing this procedure!'
        if (qm2ds%Mx == 0) write (6, *) 'excN must be > 0 to run this procedure!'
        call mexit(6, 1)
    end if
    n = qm2ds%Nb
    old_mdflag = qm2ds%mdflag
    old_iderivfl = qm2ds%iderivfl
    qm2ds%mdflag = 0
    weight = 1.d0
    if (pair) then
        qm2ds%iderivfl = 0 ! Include one-center terms in the pair response operator.
        weight = 0.5d0
    end if

    ! D_ij = (I-2*rho)*(Mi*Mj^T + Mj*Mi^T + Mi^T*Mj + Mj^T*Mi)/2.
    ! The diagonal adapter supplies Mi=Mj; omit the repeated products in that case.
    call dgemm('N', 'T', n, n, n, weight, mode_i, n, mode_j, n, 0.d0, work, n)
    if (pair) call dgemm('N', 'T', n, n, n, weight, mode_j, n, mode_i, n, 1.d0, work, n)
    call dgemm('T', 'N', n, n, n, weight, mode_i, n, mode_j, n, 1.d0, work, n)
    if (pair) call dgemm('T', 'N', n, n, n, weight, mode_j, n, mode_i, n, 1.d0, work, n)
    call Iminus2rho(n, qm2ds%Np, work, rhoTZ)

    if (calc_Z) then
        call mo2sitef(n, qm2ds%vhf, rhoTZ, ao_mode, scratch)
        ao_potential = 0.d0
        call Vxi(qm2_params, qmmm_mpi, qm2_struct, qm2ds, qmmm_struct, ao_mode, ao_potential)
        if (cosmo_c_struct%solvent_model > 0) then
            tmp = 0.d0
            if (cosmo_c_struct%potential_type == 3) then
                call VxiM(cosmo_c_struct, qm2ds, ao_mode, tmp)
            else if (cosmo_c_struct%potential_type == 2) then
                call rcnfld(qm2_params, qmmm_nml, cosmo_c_struct, qm2_struct, qmmm_struct, tmp, ao_mode, n)
            end if
            tmp = 2.d0*tmp
            call VxiM_end(qm2_struct, ao_potential, tmp)
        end if
        call site2mof(n, qm2ds%vhf, ao_potential, work, scratch)
        call Iminus2rho(n, qm2ds%Np, work, qm2ds%rhoLZ)
        call project(n, qm2ds%Np, qm2ds%Nh, qm2ds%rhoLZ)

        call mo2sitef(n, qm2ds%vhf, mode_i, ao_mode, scratch)
        ao_potential = 0.d0
        call Vxi(qm2_params, qmmm_mpi, qm2_struct, qm2ds, qmmm_struct, ao_mode, ao_potential)
        if (cosmo_c_struct%solvent_model == 1) then
            tmp = 0.d0
            if (cosmo_c_struct%potential_type == 3) then
                call VxiM(cosmo_c_struct, qm2ds, ao_mode, tmp)
            else if (cosmo_c_struct%potential_type == 2) then
                call rcnfld(qm2_params, qmmm_nml, cosmo_c_struct, qm2_struct, qmmm_struct, tmp, ao_mode, n)
            end if
            call VxiM_end(qm2_struct, ao_potential, tmp)
        end if
        call site2mof(n, qm2ds%vhf, ao_potential, vi, scratch)
        if (pair) then
            call mo2sitef(n, qm2ds%vhf, mode_j, ao_mode, scratch)
            ao_potential = 0.d0
            call Vxi(qm2_params, qmmm_mpi, qm2_struct, qm2ds, qmmm_struct, ao_mode, ao_potential)
            call site2mof(n, qm2ds%vhf, ao_potential, vj, scratch)
        else
            vj = vi
        end if

        ! C_ij = ([L*Mi^T,V(Mj)] + [L*Mj^T,V(Mi)])/2, L=I-2*rho.
        work = transpose(mode_i)
        call Iminus2rho(n, qm2ds%Np, work, left)
        call dgemm('N', 'N', n, n, n, weight, left, n, vj, n, 0.d0, cross, n)
        call dgemm('N', 'N', n, n, n, -weight, vj, n, left, n, 1.d0, cross, n)
        if (pair) then
            work = transpose(mode_j)
            call Iminus2rho(n, qm2ds%Np, work, left)
            call dgemm('N', 'N', n, n, n, weight, left, n, vi, n, 1.d0, cross, n)
            call dgemm('N', 'N', n, n, n, -weight, vi, n, left, n, 1.d0, cross, n)
        end if
        call symmetr(n, cross)
        if (cosmo_c_struct%solvent_model == 2 .or. cosmo_c_struct%solvent_model == 4) then
            call commutator(ao_mode, cosmo_c_struct%v_solvent_difdens, n, tmp, .true.)
            call commutator(tmp, ao_mode, n, work, .false.)
            call site2mof(n, qm2ds%vhf, work, tmp, scratch)
            cross = cross - tmp
        end if
        call Iminus2rho(n, qm2ds%Np, cross, qm2ds%eta_tz)
        call project(n, qm2ds%Np, qm2ds%Nh, qm2ds%eta_tz)
        do i = 1, n*n
            qm2ds%rhoLZ(i) = qm2ds%rhoLZ(i) - 2*qm2ds%eta_tz(i)
        end do

        solvent_model_1 = 0
        if (cosmo_c_struct%solvent_model > 0 .and. cosmo_c_struct%solvent_model /= 4) solvent_model_1 = 99
        call solve_rhotz_response(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, &
            qmmm_struct, state_i, state_j, rhoTZ, solvent_model_1)
    end if
    if (pair) then
        qm2ds%mdflag = old_mdflag
        qm2ds%iderivfl = old_iderivfl
    end if
end subroutine calc_rhotz_modes

subroutine solve_rhotz_response(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, qmmm_struct, &
    state_i, state_j, rhoTZ, solvent_model_1)
    use qm2_davidson_module, only : qm2_davidson_structure_type
    use qmmm_module, only : qm2_structure, qmmm_mpi_structure
    use cosmo_C, only : cosmo_C_structure
    use qmmm_struct_module, only : qmmm_struct_type
    use qm2_params_module, only : qm2_params_type
    use qmmm_nml_module, only : qmmm_nml_type

    implicit none
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qmmm_mpi_structure), intent(inout) :: qmmm_mpi
    type(cosmo_C_structure), intent(inout) :: cosmo_c_struct
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qm2_davidson_structure_type), intent(inout) :: qm2ds
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    integer, intent(in) :: state_i, state_j, solvent_model_1
    _REAL_, intent(inout) :: rhoTZ(qm2ds%Nb**2)
    _REAL_ :: f, ff
    integer :: i, j, im, one, ip, ih
    logical :: z_converged

    one = 1
! Now solve for Z equation LZ=rhoLZ
! Start with 0-order
    call continter(qm2ds%Nb, qm2ds%Np, qm2ds%Nh, qm2ds%Np*qm2ds%Nh, &
        qm2ds%tz_scratch(3*2*qm2ds%Np*qm2ds%Nh + 1), qm2ds%rhoLZ)
    call dcopy(2*qm2ds%Np*qm2ds%Nh, qm2ds%tz_scratch(3*2*qm2ds%Np*qm2ds%Nh + 1), &
        one, qm2ds%tz_scratch(1), one)

    f = 1.0
    z_converged = .false.

    ! Unshifted gas-phase CIS has L(z,z) = (Hz,-Hz), with H = A+B.
    if (qm2ds%idav == 1 .and. qm2ds%Mj == 0 .and. qm2ds%iderivfl == 0 .and. &
        cosmo_c_struct%solvent_model == 0 .and. cosmo_c_struct%EF == 0 .and. &
        .not. qmmm_nml%qmtheory%DFTB .and. .not. qmmm_nml%qmtheory%EXTERN) then
        if (all(qm2_params%natomic_orbs <= 4)) call try_cis_pcg(qm2ds%Ncis)
        if (z_converged) return
    end if

    ! Keep the original iteration for other operators and rejected CG solutions.
    do im = 1, max(qm2ds%icount_M, 100)
        i = 0
        do ip = 1, qm2ds%Np
            do ih = qm2ds%Np + 1, qm2ds%Nb
                i = i + 1
                ff = 1/(qm2ds%ehf(ih) - qm2ds%ehf(ip))
                qm2ds%eta_tz(i) = ff*qm2ds%tz_scratch(3*2*qm2ds%Np*qm2ds%Nh + i)
                qm2ds%eta_tz(i + qm2ds%Np*qm2ds%Nh) = &
                    -ff*qm2ds%tz_scratch(7*qm2ds%Np*qm2ds%Nh + i) ! 3*M2+M4+i
            end do
        end do
        if (im .eq. 1) then
            call dcopy(2*qm2ds%Np*qm2ds%Nh, qm2ds%eta_tz, one, &
                qm2ds%tz_scratch(2*qm2ds%Np*qm2ds%Nh + 1), one)
        else
            call summing(2*qm2ds%Np*qm2ds%Nh, qm2ds%eta_tz, &
                qm2ds%tz_scratch(2*qm2ds%Np*qm2ds%Nh + 1))
        end if
        call Lxi_testing(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, &
            qmmm_struct, qm2ds%tz_scratch(2*qm2ds%Np*qm2ds%Nh + 1), &
            qm2ds%tz_scratch(4*qm2ds%Np*qm2ds%Nh + 1), solvent_model_1)
! Check for convergency
        f = 0.0
        do j = 1, 2*qm2ds%Np*qm2ds%Nh
            qm2ds%tz_scratch(6*qm2ds%Np*qm2ds%Nh + j) = &
                qm2ds%tz_scratch(j) - qm2ds%tz_scratch(4*qm2ds%Np*qm2ds%Nh + j)
            f = f + abs(qm2ds%tz_scratch(6*qm2ds%Np*qm2ds%Nh + j)**2)
        end do
        f = sqrt(f/(2*qm2ds%Ncis))
        if (f <= qm2ds%ftol0) then
            call add_response()
            exit
        end if
    end do
    ! Never return an unrelaxed density when the response solve failed.
    if (.not. z_converged) then
        write (6, *) 'Eq. for Z: LZ=rhoLZ did not converge'
        if (state_i == 0 .and. state_j == 0) then
            write (6, *) 'Directional CIS time coupling, iteration limit: ', max(qm2ds%icount_M, 100)
        else if (state_j == 0) then
            write (6, *) 'State, iteration limit: ', state_i, max(qm2ds%icount_M, 100)
        else
            write (6, *) 'State pair, iteration limit: ', state_i, state_j, max(qm2ds%icount_M, 100)
        end if
        write (6, *) 'Residual RMS, threshold: ', f, qm2ds%ftol0
        call mexit(6, 1)
    end if

contains
    subroutine add_response()
        call expinter(qm2ds%Nb, qm2ds%Np, qm2ds%Nh, qm2ds%Ncis, &
            qm2ds%tz_scratch(2*qm2ds%Ncis + 1), qm2ds%eta_tz)
        rhoTZ = rhoTZ + qm2ds%eta_tz
        z_converged = .true.
    end subroutine add_response

    subroutine try_cis_pcg(nc)
        use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
        integer, intent(in) :: nc
        integer :: occ, virt, k, iter
        _REAL_, allocatable :: gap(:), r(:), p(:), hp(:), z(:)
        _REAL_ :: rz, rz_new, curvature, alpha, residual

        allocate(gap(nc), r(nc), p(nc), hp(nc), z(nc))
        k = 0
        do occ = 1, qm2ds%Np
            do virt = qm2ds%Np + 1, qm2ds%Nb
                k = k + 1
                gap(k) = qm2ds%ehf(virt) - qm2ds%ehf(occ)
            end do
        end do
        if (.not. all(ieee_is_finite(gap)) .or. any(gap == 0.d0)) then
            write (6, *) 'Cannot precondition the Z response with a zero or nonfinite orbital gap'
            call mexit(6, 1)
        end if
        if (any(gap < 0.d0)) return

        associate (b => qm2ds%tz_scratch(:2*nc), x => qm2ds%tz_scratch(2*nc+1:4*nc), &
                   lx => qm2ds%tz_scratch(4*nc+1:6*nc))
            ! Project the source onto (b,-b) and start from the orbital-gap estimate.
            r = 0.5d0*(b(:nc) - b(nc+1:))
            x(:nc) = r/gap
            call apply_cis(x(:nc), gap, hp)
            r = r - hp
            do iter = 1, max(qm2ds%icount_M, 100)
                ! Leave room for roundoff when reconstructing the two residual halves.
                if (norm2(r)/sqrt(dble(nc)) <= 0.5d0*qm2ds%ftol0) exit
                z = r/gap
                rz_new = dot_product(r, z)
                if (.not. ieee_is_finite(rz_new) .or. rz_new <= 0.d0) return
                if (iter == 1) then
                    p = z
                else
                    p = z + (rz_new/rz)*p
                end if
                rz = rz_new
                call apply_cis(p, gap, hp)
                curvature = dot_product(p, hp)
                if (.not. ieee_is_finite(curvature) .or. curvature <= 0.d0) return
                alpha = rz/curvature
                x(:nc) = x(:nc) + alpha*p
                r = r - alpha*hp
            end do

            ! Verify both halves with the original operator before changing the density.
            x(nc+1:) = x(:nc)
            call Lxi_testing(qm2_params, qmmm_nml, qmmm_mpi, cosmo_c_struct, qm2_struct, qm2ds, &
                qmmm_struct, x, lx, solvent_model_1)
            residual = norm2(b - lx)/sqrt(2.d0*nc)
            if (ieee_is_finite(residual) .and. residual <= qm2ds%ftol0) call add_response()
        end associate
    end subroutine try_cis_pcg

    subroutine apply_cis(p, gap, hp)
        _REAL_, intent(in) :: p(qm2ds%Ncis), gap(qm2ds%Ncis)
        _REAL_, intent(out) :: hp(qm2ds%Ncis)
        integer :: n, no, nv

        n = qm2ds%Nb
        no = qm2ds%Np
        nv = qm2ds%Nh
        ! Form C_v p C_o^T + transpose. The factor of two cancels the average in packing('s').
        call dgemm('N', 'N', n, no, nv, 1.d0, qm2ds%vhf(:,no+1:n), n, p, nv, 0.d0, qm2ds%eta, n)
        call dgemm('N', 'T', n, n, no, 2.d0, qm2ds%eta, n, qm2ds%vhf, n, 0.d0, qm2ds%xi, n)
        call packing(n, qm2ds%xi, qm2ds%xis, 's')
        call Vxi_pack(qm2_params, qmmm_mpi, qm2_struct, qm2ds, qmmm_struct, qm2ds%xis, qm2ds%etas)
        call unpacking(n, qm2ds%etas, qm2ds%xi, 's')
        call dgemm('N', 'N', n, no, n, 1.d0, qm2ds%xi, n, qm2ds%vhf, n, 0.d0, qm2ds%eta, n)
        call dgemm('T', 'N', nv, no, n, 1.d0, qm2ds%vhf(:,no+1:n), n, qm2ds%eta, n, 0.d0, hp, nv)
        hp = hp + gap*p
    end subroutine apply_cis
end subroutine solve_rhotz_response
