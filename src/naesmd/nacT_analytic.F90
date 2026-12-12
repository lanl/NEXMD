#include "dprec.fh"
#include "assert.fh"

module nacT_analytic_module

    use naesmd_constants
    use langevin_temperature
    use communism
    use dcart_xpm_module
    implicit none

    type xstep_t
        _REAL_, allocatable::R(:, :) ! coordinates before any increment
        _REAL_, allocatable:: Rp(:, :) ! coordinates at + step in (3,:) shape
        _REAL_, allocatable::Rm(:, :) ! coordinates at - step
    end type xstep_t

contains
!
    subroutine xstep_A2au(xs) ! conversion from Angstrom to atomic units
        implicit none

        type(xstep_t), pointer :: xs

        xs%Rp(:, :) = xs%Rp(:, :)/convl
        xs%Rm(:, :) = xs%Rm(:, :)/convl
        xs%R(:, :) = xs%R(:, :)/convl

        return
    end subroutine xstep_A2au
!
    subroutine xstep_au2A(xs) ! conversion from atomic units to Angstrom
        implicit none

        type(xstep_t), pointer::xs

        xs%Rp(:, :) = xs%Rp(:, :)*convl
        xs%Rm(:, :) = xs%Rm(:, :)*convl
        xs%R(:, :) = xs%R(:, :)*convl

        return
    end subroutine xstep_au2A
!
!********************************************************************
!
!********************************************************************
!
    subroutine new_xstep(sim, xx, yy, zz, xxp, yyp, zzp, xxm, yym, zzm, xs)
        implicit none

        type(xstep_t), pointer::xs

        type(simulation_t), pointer::sim
        _REAL_, intent(in)::xx(sim%Na), yy(sim%Na), zz(sim%Na)
        _REAL_, intent(in)::xxp(sim%Na), yyp(sim%Na), zzp(sim%Na)
        _REAL_, intent(in)::xxm(sim%Na), yym(sim%Na), zzm(sim%Na)

        xs%R(1, :) = xx(:)
        xs%R(2, :) = yy(:)
        xs%R(3, :) = zz(:)

        xs%Rp(1, :) = xxp(:)
        xs%Rp(2, :) = yyp(:)
        xs%Rp(3, :) = zzp(:)

        xs%Rm(1, :) = xxm(:)
        xs%Rm(2, :) = yym(:)
        xs%Rm(3, :) = zzm(:)

        return
    end subroutine new_xstep
!
!********************************************************************
!
!  This is a new version of subrotine xxpxxm.
!  It calculates coordinates at time +/-dtnact
!  JAKB, there are many pointers in here making it confusing
!********************************************************************
!
    subroutine new_xstep_dtnact(sim, xxx, yyy, zzz, xs)
        use naesmd_module
        implicit none

        type(simulation_t), pointer::sim
        type(xstep_t), pointer::xs
        _REAL_, target, intent(in)::xxx(sim%Na), yyy(sim%Na), zzz(sim%Na)
        integer k, j
        type(realp_t) :: vv(3), aa(3)
        type(realp_t) :: r(3)

        vv(1)%p => sim%naesmd%vxold
        vv(2)%p => sim%naesmd%vyold
        vv(3)%p => sim%naesmd%vzold
        aa(1)%p => sim%naesmd%axold
        aa(2)%p => sim%naesmd%ayold
        aa(3)%p => sim%naesmd%azold
        r(1)%p => xxx
        r(2)%p => yyy
        r(3)%p => zzz

        do j = 1, sim%naesmd%natom
            if (sim%naesmd%ensemble .eq. 'energy' .or. sim%naesmd%ensemble .eq. 'temper') then
                do k = 1, 3
                    xs%Rp(k, j) = r(k)%p(j) + vv(k)%p(j)*sim%naesmd%dtnact &
                        + aa(k)%p(j)*0.5d0*sim%naesmd%dtnact*sim%naesmd%dtnact

                    xs%Rm(k, j) = r(k)%p(j) - vv(k)%p(j)*sim%naesmd%dtnact &
                        - aa(k)%p(j)*0.5d0*sim%naesmd%dtnact*sim%naesmd%dtnact
                end do

            else if (sim%naesmd%ensemble .eq. 'langev') then
                do k = 1, 3
                    xs%Rp(k, j) = r(k)%p(j) + vv(k)%p(j)*sim%naesmd%vfric(j)/sim%naesmd%dtmdqt*sim%naesmd%dtnact &
                        + aa(k)%p(j)*sim%naesmd%afric(j)/(sim%naesmd%dtmdqt*sim%naesmd%dtmdqt)*sim%naesmd%dtnact*sim%naesmd%dtnact &
                        + sim%naesmd%prand(k, j)/sim%naesmd%dtmdqt*sim%naesmd%dtnact

                    xs%Rm(k, j) = r(k)%p(j) - vv(k)%p(j)*sim%naesmd%vfric(j)/sim%naesmd%dtmdqt*sim%naesmd%dtnact &
                        - aa(k)%p(j)*sim%naesmd%afric(j)/(sim%naesmd%dtmdqt*sim%naesmd%dtmdqt)*sim%naesmd%dtnact*sim%naesmd%dtnact &
                        - sim%naesmd%prand(k, j)/sim%naesmd%dtmdqt*sim%naesmd%dtnact
                end do
            end if
        end do

        xs%R(1, :) = xxx(:)
        xs%R(2, :) = yyy(:)
        xs%R(3, :) = zzz(:)

        return
    end subroutine new_xstep_dtnact
!
!********************************************************************
!
!********************************************************************
!
    subroutine new_xstep_dtnact_r3(sim, r, xs)
        use naesmd_module, only : realp_t
        implicit none

        type(xstep_t), pointer::xs

        type(simulation_t), pointer::sim
        type(realp_t), intent(in)::r(3)

        call new_xstep_dtnact(sim, r(1)%p, r(2)%p, r(3)%p, xs)

        return
    end subroutine new_xstep_dtnact_r3

!********************************************************************
!
!  This version is similar to the nacT_analytic in the old code
!  main body is copied from sqm/nacr.F90
!
!********************************************************************
!
    function nacT_direct_ihc(sim, ihop, icheck, xstep)

        use qm2_davidson_module
        use naesmd_constants, only : kcalev

        implicit none

        _REAL_ nacT_direct_ihc ! function result
        type(simulation_t), pointer::sim
        integer, intent(in)::ihop, icheck
        type(xstep_t), pointer::xstep

        ! NEW OR MODIFIED VARIABLES
        integer M4_M, M2_M, Np, Nh, Nb, Mx_M, Mx

        ! OLD VARIABLES (MAY BE DEPRECATED)
        _REAL_ fPi, fbar, ff0, ff1, ff11
        integer one, N3

        parameter(fPi=3.1415926535898d0)
        parameter(fbar=0.05d0)  ! maximum dE in numerical derivative, eV.
        integer Na

        Na = sim%qmmm%nquant_nlink ! number of atoms
        N3 = 3*sim%qmmm%nquant_nlink ! number of degrees of freedom

        one = 1
        ff0 = 0.0
        ff1 = 1.0
        ff11 = -1.0

        Na = sim%qmmm%nquant_nlink
        Np = sim%dav%Np
        Nh = sim%dav%Nh
        Nb = sim%dav%Nb
        M4_M = sim%dav%Np*sim%dav%Nh
        M2_M = M4_M*2
        Mx = sim%dav%Mx
        Mx_M = Mx

        ! Note, Davidson must be run prior to this for these assignments
        if (sim%qmmm%qm_mm_first_call) then
            write (6, *) 'sqm_energy() must be run once before executing this procedure!'

            if (sim%dav%Mx == 0) write (6, *) 'excN must be > 0 to run this procedure!'
            call mexit(6, 1)
        end if

        call getmodef(M2_M, Mx_M, Np, Nh, ihop, sim%dav%cmdqt, sim%dav%nacr_scratch)
        call getmodef(M2_M, Mx_M, Np, Nh, icheck, sim%dav%cmdqt, sim%dav%eta_scratch)

        call dgemm('N', 'T', Nb, Nb, Nb, ff1, sim%dav%nacr_scratch, Nb, &
            sim%dav%eta_scratch, Nb, ff0, sim%dav%eta, Nb)
        call dgemm('T', 'N', Nb, Nb, Nb, ff1, sim%dav%eta_scratch, Nb, &
            sim%dav%nacr_scratch, Nb, ff1, sim%dav%eta, Nb)
        call Iminus2rho(Nb, Np, sim%dav%eta, sim%dav%xi)
        call mo2sitef(Nb, sim%dav%vhf, sim%dav%xi, sim%dav%eta, sim%dav%xi_scratch)

        ! Above eta contains transition density martix between sim%naesmd%state
        ! ihop and icheck in AO

        ! Above xi and xi_scratch_2 contain transition density martices
        ! for states ihop and icheck in AO

        ! Term Tr(F^x rho_ij) (only symmetric part contributes)
        call packing(Nb, sim%dav%eta, sim%dav%nacr_scratch, 's')

        nacT_direct_ihc = dcart1_xpm(sim%qnml, sim%qparams, sim%qmpi, sim%qm2, sim%dav, sim%qmmm, sim%dav%nacr_scratch, xstep%Rp, xstep%Rm)

        nacT_direct_ihc = nacT_direct_ihc*kcalev &
            /(sim%dav%e0(sim%dav%kx(icheck)) - sim%dav%e0(sim%dav%kx(ihop))) &
            /sim%naesmd%dtnact/2.d0
        ! factor of 2. is because dt = 2.0 * sim%naesmd%dtnact

        flush (6)

        return
    end function nacT_direct_ihc
!
!********************************************************************
!  Wrapper for NACT called from the program
!********************************************************************
!
    subroutine nacT_direct(sim, nact, xs)

        use dcart_xpm_module
        use constants, only : EV_TO_KCAL
        use ElementOrbitalIndex, only : MaxValenceOrbitals, MaxValenceDimension
        use qm2_pm6_hof_module
        use dh_correction_module, only : dh_correction_grad
        use qm2_davidson_module ! CML 7/13/12

        implicit none

        type(simulation_t), pointer::sim
        _REAL_, intent(inout)::nact(:, :)

        _REAL_ psum(MaxValenceOrbitals**2*3)
        _REAL_ xyz_qmi(3), xyz_qmj(3)
        _REAL_ :: Fm(MaxValenceOrbitals*(MaxValenceOrbitals*2 + 1)) !BTN 10/08/2017 place to store fock matrix
        _REAL_ :: Fp(size(Fm)), Wm(MaxValenceDimension**2), Wp(MaxValenceDimension**2)
        _REAL_, allocatable :: fdot(:,:), wdot(:)
        _REAL_ :: scale
        logical :: complete

        integer natqmi, natqmj, qmitype, qmjtype
        integer ii, iif, iil, jj, jjf, jjl, ij
        integer i, j, ni, nj, kr, nw, ao(2*MaxValenceOrbitals)
        integer jstart, jend
        type(xstep_t), pointer::xs

        nact = 0.d0

        complete = use_complete_pair_nac(sim)
        if (complete) then
            if (sim%excN < 2) return
            if (sim%excN > sim%dav%Mx) then
                write (6, *) 'CIS NAC state indices out of range: ', sim%excN
                call mexit(6, 1)
            end if
            if (sim%qnml%qmqm_exc_analyt) then
                write (6, *) 'QMMM: Analytical excited state derivatives are not implemented! Exiting.'
                call mexit(6, 1)
            end if
            allocate(fdot(sim%dav%Nb,sim%dav%Nb), wdot(sim%qm2%n2el))
            fdot = 0.d0
            wdot = 0.d0
            scale = 0.5d0/sim%naesmd%dtnact
        end if

        kr = 1
#ifdef MPI
        kr = sim%qmpi%two_e_offset + 1
        do ii = sim%qmpi%nquant_nlink_istart, sim%qmpi%nquant_nlink_iend
            jstart = sim%qmpi%nquant_nlink_jrange(1, ii)
            jend = sim%qmpi%nquant_nlink_jrange(2, ii)
#else
        do II = 2, sim%qmmm%nquant_nlink
            jstart = 1
            jend = ii - 1
#endif
            !Loop over all pairs of quantum atoms
            iif = sim%qparams%orb_loc(1, II)
            iil = sim%qparams%orb_loc(2, II)
            qmitype = sim%qmmm%qm_atom_type(ii)
            natqmi = sim%qmmm%iqm_atomic_numbers(II)
            do JJ = jstart, jend !jj=1,ii-1
                !  FORM DIATOMIC MATRICES
                jjf = sim%qparams%orb_loc(1, JJ)
                jjl = sim%qparams%orb_loc(2, JJ)
                !   GET FIRST ATOM
                qmjtype = sim%qmmm%qm_atom_type(jj)
                natqmj = sim%qmmm%iqm_atomic_numbers(JJ)
                ni = iil - iif + 1
                nj = jjl - jjf + 1
                ao(1:nj+ni) = [(i, i=jjf,jjl), (i, i=iif,iil)]
                ij = 0
                do i = 1, nj+ni
                    do j = 1, i
                        ij = ij + 1
                        psum(ij) = sim%qm2%den_matrix(sim%qparams%pascal_tri1(ao(i)) + ao(j))
                    end do
                end do

                xyz_qmi(:) = xs%rm(:, ii)*convl
                xyz_qmj(:) = xs%rm(:, jj)*convl
                call qm2_dhc1(sim%rij, sim%qparams, sim%qnml, sim%qm2, sim%qmmm, psum, ii, jj, &
                    qmitype, qmjtype, xyz_qmi, xyz_qmj, natqmi, natqmj, iif, iil, jjf, &
                    jjl, Fm, Wm)

                xyz_qmi(:) = xs%rp(:, ii)*convl
                xyz_qmj(:) = xs%rp(:, jj)*convl
                call qm2_dhc1(sim%rij, sim%qparams, sim%qnml, sim%qm2, sim%qmmm, psum, ii, jj, &
                    qmitype, qmjtype, xyz_qmi, xyz_qmj, natqmi, natqmj, iif, iil, jjf, &
                    jjl, Fp, Wp)

                if (complete) then
                    ! Reuse both displaced Fock builds for the two-electron derivative.
                    nw = sim%qparams%pascal_tri2(ni)*sim%qparams%pascal_tri2(nj)
                    wdot(kr:kr+nw-1) = (Wp(:nw) - Wm(:nw))*scale
                    kr = kr + nw
                    ij = 0
                    do i = 1, nj+ni
                        do j = 1, i
                            ij = ij + 1
                            fdot(ao(i),ao(j)) = fdot(ao(i),ao(j)) + (Fp(ij) - Fm(ij))*scale
                        end do
                    end do
                else
                    sim%qm2%fock_matrix_dp(sim%qparams%pascal_tri1(ii - 1) + jj, 1:ij) = Fp(:ij) - Fm(:ij)
                end if
            end do
        end do

        if (complete) then
            do i = 2, sim%dav%Nb
                fdot(1:i-1,i) = fdot(i,1:i-1)
            end do
            call cis_time_couplings(sim, fdot, wdot, nact)
            return
        end if

        call xstep_au2A(xs)
        !FIXME nacT_direct_ihc calls part of derivative each time.. is this necessary
        !or calculated previously?
        do i = 2, sim%excN
            do j = 1, i - 1
                nact(i, j) = nacT_direct_ihc(sim, i, j, xs) ! notice i corresponds to
                ! ihop, i - icheck
                nact(j, i) = -nact(i, j)
            end do
        end do

        call xstep_A2au(xs)

        return
    end subroutine nacT_direct

    subroutine cis_time_couplings(sim, fdot, wdot, nact)
        type(simulation_t), pointer :: sim
        _REAL_, intent(in) :: fdot(sim%dav%Nb,sim%dav%Nb), wdot(sim%qm2%n2el)
        _REAL_, intent(out) :: nact(:, :)
        integer :: i, j, n, np, nh, ncis, ns, old_md, old_deriv
        _REAL_ :: gap, scale, ei, ej
        _REAL_, allocatable :: y(:,:), potential(:,:), mode(:,:), ao(:,:), q(:,:), v(:,:), t(:,:), scratch(:,:)
        _REAL_, allocatable :: density(:), action(:), vec(:), values(:,:)

        n = sim%dav%Nb
        np = sim%dav%Np
        nh = sim%dav%Nh
        ncis = np*nh
        ns = sim%excN
        old_md = sim%dav%mdflag
        old_deriv = sim%dav%iderivfl
        sim%dav%mdflag = 0
        sim%dav%iderivfl = 0
        allocate(y(n,n), potential(n,n), mode(n,n), ao(n,n), q(n,n), v(n,n), t(n,n), scratch(n,n))
        allocate(density(sim%dav%Lt), action(sim%dav%Lt), vec(2*ncis), values(ns,ns))

        ! K = I-2*rho and L^T = K L K.  Solve L y = K Fdot once for this direction.
        ! Each pair's response contribution is then <K y, rhoLZ_ij>.
        call site2mof(n, sim%dav%vhf, fdot, potential, scratch)
        call Iminus2rho(n, np, potential, sim%dav%rhoLZ)
        call project(n, np, nh, sim%dav%rhoLZ)
        scale = norm2(sim%dav%rhoLZ)
        y = 0.d0
        if (scale > 0.d0) then
            ! Keep the response tolerance independent of the speed of the nuclei.
            sim%dav%rhoLZ = sim%dav%rhoLZ/scale
            call solve_rhotz_response(sim%qparams, sim%qnml, sim%qmpi, sim%cosmo, sim%qm2, sim%dav, sim%qmmm, 0, 0, y, 0)
            y = y*scale
            call symmetr(n, y)
        end if
        call mo2sitef(n, sim%dav%vhf, y, t, scratch)
        v = 0.d0
        call Vxi(sim%qparams, sim%qmpi, sim%qm2, sim%dav, sim%qmmm, t, v)
        call site2mof(n, sim%dav%vhf, v, t, scratch)
        potential = potential + t

        ! Factor the pair contraction into one action per followed CIS mode.
        do j = 1, ns
            vec(ncis+1:) = 0.d0
            vec(:ncis) = sim%dav%cmdqt(:ncis,j)
            call expinter(n, np, nh, ncis, vec, mode)
            call mo2sitef(n, sim%dav%vhf, mode, ao, scratch)
            t = 0.d0
            call Vxi(sim%qparams, sim%qmpi, sim%qm2, sim%dav, sim%qmmm, ao, t)
            call site2mof(n, sim%dav%vhf, t, v, scratch)
            call commutator(mode, potential, n, q, .false.)
            call commutator(v, y, n, t, .false.)
            q = q - 2.d0*t

            ! Explicit mixed derivative with both symmetric and skew exchange.
            call packing(n, ao, density, 's')
            action = 0.d0
            call qm2_fock2(sim%qmpi, sim%qparams, sim%qm2, sim%qmmm, action, density, wdot, sim%qparams%orb_loc, .false.)
            call unpacking(n, action, t, 's')
            call packing(n, ao, density, 'u')
            action = 0.d0
            call qm2_fock2(sim%qmpi, sim%qparams, sim%qm2, sim%qmmm, action, density, wdot, sim%qparams%orb_loc, .true.)
            call unpacking(n, action, v, 'u')
            t = t + v
            call site2mof(n, sim%dav%vhf, t, v, scratch)
            q = q + 2.d0*v
            call continter(n, np, nh, ncis, vec, q)
            call dgemv('T', ncis, ns, 1.d0, sim%dav%cmdqt, 2*ncis, vec, 1, 0.d0, values(:,j), 1)
        end do
        sim%dav%mdflag = old_md
        sim%dav%iderivfl = old_deriv

        nact = 0.d0
        do i = 2, ns
            ei = sim%dav%e0(sim%dav%kx(i))
            do j = 1, i-1
                ej = sim%dav%e0(sim%dav%kx(j))
                gap = ej - ei
                if (abs(gap) <= epsilon(gap)*max(1.d0,abs(ei),abs(ej))) then
                    write (6, *) 'CIS NAC undefined for degenerate states: ', i, j
                    call mexit(6, 1)
                end if
                nact(i,j) = 0.5d0*(values(i,j) + values(j,i))/gap
                nact(j,i) = -nact(i,j)
            end do
        end do
    end subroutine cis_time_couplings

    ! Public entry point, including time-coupling performance accounting.
    subroutine nacT_analytic(sim, nact, xstep)
        implicit none
        type(simulation_t), pointer::sim
        type(xstep_t), pointer::xstep
        _REAL_, intent(inout)::nact(:, :)
        _REAL_ t_start, t_finish
        call cpu_time(t_start)
        call nacT_direct(sim, nact, xstep)
        call cpu_time(t_finish)
        sim%time_nact_took = sim%time_nact_took + t_finish - t_start
        return
    end subroutine nacT_analytic

end module nacT_analytic_module!
