#include "dprec.fh"

subroutine nacR_analytic(qm2_params, qmmm_nml, qmmm_mpi, qm2_rij_eqns, qm2_struct, qm2ds, qmmm_struct, &
    xyz_in, ihop, icheck, cosmo, complete_pair)
    use qmmm_module, only : qm2_structure, qmmm_mpi_structure, qm2_rij_eqns_structure
    use qm2_davidson_module, only : qm2_davidson_structure_type
    use constants, only : KCAL_TO_EV
    use qmmm_struct_module, only : qmmm_struct_type
    use qmmm_nml_module, only : qmmm_nml_type
    use qm2_params_module, only : qm2_params_type
    use cosmo_C, only : cosmo_C_structure
    implicit none
    type(qm2_rij_eqns_structure), intent(inout) :: qm2_rij_eqns
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qmmm_mpi_structure), intent(inout) :: qmmm_mpi
    type(cosmo_C_structure), intent(inout) :: cosmo
    type(qm2_davidson_structure_type), intent(inout) :: qm2ds
    _REAL_, intent(in) :: xyz_in(3*qmmm_struct%nquant_nlink)
    integer, intent(in) :: ihop, icheck
    logical, intent(in) :: complete_pair
    _REAL_ :: mode_i(qm2ds%Nb, qm2ds%Nb), mode_j(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: ao_i(qm2ds%Nb, qm2ds%Nb), ao_j(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: pair_mo(qm2ds%Nb**2), pair_ao(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: scratch(qm2ds%Nb, qm2ds%Nb)
    _REAL_ :: pair_packed(qm2ds%Lt), symmetric(qm2ds%Lt, 2), skew(qm2ds%Lt, 2)
    _REAL_ :: xyz(3, qmmm_struct%nquant_nlink), gradient(3, qmmm_struct%nquant_nlink)
    _REAL_ :: gap, energy_scale
    integer :: i, ip, ih, atom, Nb, Np, Nh, M2_M, Mx_M

    if (qmmm_struct%qm_mm_first_call) then
        write (6, *) 'sqm_energy() must be run once before executing this procedure!'
        if (qm2ds%Mx == 0) write (6, *) 'excN must be > 0 to run this procedure!'
        call mexit(6, 1)
    end if
    if (complete_pair) then
        if (min(ihop, icheck) < 1 .or. max(ihop, icheck) > qm2ds%Mx) then
            write (6, *) 'CIS NAC state indices out of range: ', ihop, icheck
            call mexit(6, 1)
        end if
        if (ihop == icheck) then
            qm2ds%dij = 0.d0
            return
        end if
    end if
    ! nacR_analytic_wrap reverses this internal sign for the public NAC.
    gap = qm2ds%e0(qm2ds%kx(ihop)) - qm2ds%e0(qm2ds%kx(icheck))
    if (complete_pair) then
        energy_scale = max(1.d0, abs(qm2ds%e0(qm2ds%kx(ihop))), abs(qm2ds%e0(qm2ds%kx(icheck))))
        if (abs(gap) <= epsilon(gap)*energy_scale) then
            write (6, *) 'CIS NAC undefined for degenerate states: ', ihop, icheck
            call mexit(6, 1)
        end if

        ! Use followed CIS phases without reading the inactive RPA half.
        mode_i = 0.d0
        mode_j = 0.d0
        i = 0
        do ip = 1, qm2ds%Np
            do ih = qm2ds%Np + 1, qm2ds%Nb
                i = i + 1
                mode_i(ip, ih) = qm2ds%cmdqt(i, ihop)
                mode_j(ip, ih) = qm2ds%cmdqt(i, icheck)
            end do
        end do
        call calc_rhotz_modes(qm2_params, qmmm_nml, qmmm_mpi, cosmo, qm2_struct, qm2ds, &
            qmmm_struct, mode_i, mode_j, ihop, icheck, pair_mo, .true.)
        call mo2sitef(qm2ds%Nb, qm2ds%vhf, pair_mo, pair_ao, scratch)
        call packing(qm2ds%Nb, pair_ao, pair_packed, 's')
        call mo2sitef(qm2ds%Nb, qm2ds%vhf, mode_i, ao_i, scratch)
        call mo2sitef(qm2ds%Nb, qm2ds%vhf, mode_j, ao_j, scratch)
        call packing(qm2ds%Nb, ao_i, symmetric(:, 1), 's')
        call packing(qm2ds%Nb, ao_j, symmetric(:, 2), 's')
        call packing(qm2ds%Nb, ao_i, skew(:, 1), 'u')
        call packing(qm2ds%Nb, ao_j, skew(:, 2), 'u')
    else
        ! Retain the unrelaxed interstate density for the excluded methods.
        Np = qm2ds%Np
        Nh = qm2ds%Nh
        Nb = qm2ds%Nb
        M2_M = 2*Np*Nh
        Mx_M = qm2ds%Mx
        qm2ds%nacr_scratch = 0
        call getmodef(M2_M, Mx_M, Np, Nh, ihop, qm2ds%cmdqt, qm2ds%nacr_scratch)
        call getmodef(M2_M, Mx_M, Np, Nh, icheck, qm2ds%cmdqt, qm2ds%eta_scratch)
        call dgemm('N', 'T', Nb, Nb, Nb, 1.d0, qm2ds%nacr_scratch, Nb, qm2ds%eta_scratch, Nb, 0.d0, qm2ds%eta, Nb)
        call dgemm('T', 'N', Nb, Nb, Nb, 1.d0, qm2ds%eta_scratch, Nb, qm2ds%nacr_scratch, Nb, 1.d0, qm2ds%eta, Nb)
        call Iminus2rho(Nb, Np, qm2ds%eta, qm2ds%xi)
        call mo2sitef(Nb, qm2ds%vhf, qm2ds%xi, qm2ds%eta, qm2ds%xi_scratch)
        call packing(Nb, qm2ds%eta, qm2ds%nacr_scratch, 's')
        pair_packed = qm2ds%nacr_scratch(:qm2ds%Lt)
    end if

    xyz = reshape(xyz_in, shape(xyz))
    gradient = 0.d0
    call dcart1(qmmm_nml, qm2_params, qm2_rij_eqns, qmmm_mpi, qm2_struct, qm2ds, &
        qmmm_struct, gradient, qm2_struct%den_matrix, pair_packed, xyz)
    if (complete_pair) then
        call dcart2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qm2ds, qmmm_struct, &
            gradient, symmetric(:, 1), symmetric(:, 2), xyz, .false.)
        call dcart2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qm2ds, qmmm_struct, &
            gradient, skew(:, 1), skew(:, 2), xyz, .true.)
    end if
    do atom = 1, qmmm_struct%nquant_nlink
        qm2ds%dij(3*atom - 2:3*atom) = gradient(:, atom)*KCAL_TO_EV/gap
    end do
end subroutine nacR_analytic
