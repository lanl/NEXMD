! <compile=optimized>
#include "copyright.h"
#include "dprec.fh"

! CML Keep an eye on qm2_get_qm_forces() in future versions to make sure we
! CML implement any changes made to them so we can make the same changes in
! CML this subroutine, as well as DCART1() and qm2_get_exc_forces(), since they are based
! CML on the same subroutine. 7/13/12

subroutine dcart2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qm2ds, qmmm_struct, &
    dxyzqm, xisu_left, xisu_right, xyz_in, skew)
!Current code maintained by: Ross Walker (TSRI 2004)

! Explicit integral derivative of 2 <left, G(right)> for QM-QM interactions.
! Both packed densities must have the same symmetry, selected by skew.
! The right density forms the Fock action; the left density contracts it.
! For left=right this is the existing state-gradient quadratic contraction.

! xyz_in - QM Atom Coordinates
! dxyzqm - Accumulated positive energy-gradient contribution (kcal/mol/angstrom).

    use constants, only : EV_TO_KCAL
    use ElementOrbitalIndex, only : MaxValenceOrbitals
    use qmmm_module, only : qm2_structure, qmmm_mpi_structure, qm2_rij_eqns_structure
    use qm2_pm6_hof_module
    use dh_correction_module, only : dh_correction_grad
    use qm2_davidson_module ! CML 7/13/12
    use qmmm_struct_module, only : qmmm_struct_type
    use qm2_davidson_module, only : qm2_davidson_structure_type
    use qm2_params_module, only : qm2_params_type
    use qmmm_nml_module, only : qmmm_nml_type

    implicit none
    type(qm2_rij_eqns_structure), intent(inout) :: qm2_rij_eqns
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qm2_davidson_structure_type), intent(in) :: qm2ds
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    _REAL_, parameter :: change = 2.0D-6, halfChange = change/2.0D0, oneChange = 1.0D0/change
    _REAL_, parameter :: delAdj = 1.0D-8, twoOnedelAdj = 0.5D0/delAdj

!Passed in
    _REAL_, intent(inout) :: dxyzqm(3, qmmm_struct%nquant_nlink)
    _REAL_, intent(in) :: xyz_in(3, qmmm_struct%nquant_nlink)        ! CML Just in case we don't update coords in qmmm_struct 7/13/12
    _REAL_, intent(in) :: xisu_left(qm2ds%Nb*(qm2ds%Nb + 1)/2)
    _REAL_, intent(in) :: xisu_right(qm2ds%Nb*(qm2ds%Nb + 1)/2)
    logical, intent(in) :: skew
!Local

    _REAL_ e_repul(22) !Used when qmqm_erep_incore = false
    _REAL_ pair_force(3)
    integer loop_count !Keeps track of number of times through nquant * (nquant-1)/2 loop
    _REAL_ psum_left(MaxValenceOrbitals**2*3), psum_right(MaxValenceOrbitals**2*3)
    _REAL_ xyz_qmi(3), xyz_qmj(3), vec_qm_qm1, vec_qm_qm2, vec_qm_qm3
    integer natqmi, natqmj, qmitype, qmjtype
    integer ii, iif, iil, jj, jjf, jjl, ij
    integer i, j, k, l
    integer n_atomic_orbi, n_atomic_orbj
    integer jstart, jend
    _REAL_ aa, ee, deriv, angle, refh, heat, sum
    _REAL_ corei, corej
    _REAL_ betasas, betasap, betapas, betapap
    _REAL_ bdd1i, bdd2i, bdd3i, bdd1j, bdd2j, bdd3j
    _REAL_ qqi, qqi2, qqj, qqj2, ddi, ddj
    _REAL_ htype, fqmii(3)
    integer natom

    if (qmmm_nml%qmqm_exc_analyt) then !We do analytical derivatives
        ! CML as of right now, fully analytical derivatives for the excited
        ! CML state are not possible. So, we must exit.
        write (6, *) 'QMMM: Analytical excited state derivatives are not implemented! Exiting.'
        call mexit(6, 1)
    else !We will do (pseudo numerical derivatives)
!************** PSEUDO NUMERICAL DERIVATIVES **************
#ifdef MPI
        do ii = qmmm_mpi%nquant_nlink_istart, qmmm_mpi%nquant_nlink_iend
            jstart = qmmm_mpi%nquant_nlink_jrange(1, ii)
            jend = qmmm_mpi%nquant_nlink_jrange(2, ii)
#else
        do II = 2, qmmm_struct%nquant_nlink
            jstart = 1
            jend = ii - 1
#endif
            !Loop over all pairs of quantum atoms
            iif = qm2_params%orb_loc(1, II)
            iil = qm2_params%orb_loc(2, II)
            qmitype = qmmm_struct%qm_atom_type(ii)
            natqmi = qmmm_struct%iqm_atomic_numbers(II)
            xyz_qmi(1) = xyz_in(1, II)
            xyz_qmi(2) = xyz_in(2, II)
            xyz_qmi(3) = xyz_in(3, II)
            do JJ = jstart, jend !jj=1,ii-1
!  FORM DIATOMIC MATRICES
                jjf = qm2_params%orb_loc(1, JJ)
                jjl = qm2_params%orb_loc(2, JJ)
!   GET FIRST ATOM
                qmjtype = qmmm_struct%qm_atom_type(jj)
                natqmj = qmmm_struct%iqm_atomic_numbers(JJ)
                xyz_qmj(1) = xyz_in(1, JJ)
                xyz_qmj(2) = xyz_in(2, JJ)
                xyz_qmj(3) = xyz_in(3, JJ)
                IJ = 0
                do I = jjf, jjl
                    K = qm2_params%pascal_tri1(i) + jjf - 1
                    do J = jjf, I
                        IJ = IJ + 1
                        K = K + 1
                        psum_left(IJ) = xisu_left(K)
                        psum_right(IJ) = xisu_right(K)
                    end do
                end do
! GET SECOND ATOM FIRST ATOM INTERSECTION
                do I = iif, iil
                    L = qm2_params%pascal_tri1(i)
                    K = L + jjf - 1
                    do J = jjf, jjl
                        IJ = IJ + 1
                        K = K + 1
                        psum_left(IJ) = xisu_left(K)
                        psum_right(IJ) = xisu_right(K)
                    end do
                    K = L + iif - 1
                    do L = iif, I
                        K = K + 1
                        IJ = IJ + 1
                        psum_left(IJ) = xisu_left(K)
                        psum_right(IJ) = xisu_right(K)
                    end do
                end do
                do K = 1, 3
                    xyz_qmi(K) = xyz_qmi(K) + halfChange
                    call qm2_dhc2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qmmm_struct, &
                        psum_left, psum_right, ii, jj, qmitype, qmjtype, xyz_qmi, xyz_qmj, natqmi, natqmj, iif, iil, jjf, &
                        jjl, AA, skew)
                    xyz_qmi(K) = xyz_qmi(K) - change
                    call qm2_dhc2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qmmm_struct, &
                        psum_left, psum_right, ii, jj, qmitype, qmjtype, xyz_qmi, xyz_qmj, natqmi, natqmj, iif, iil, jjf, &
                        jjl, EE, skew)
                    xyz_qmi(K) = xyz_qmi(K) + halfChange

                    DERIV = (EE - AA)*EV_TO_KCAL*onechange
                    dxyzqm(K, II) = dxyzqm(K, II) - DERIV
                    dxyzqm(K, JJ) = dxyzqm(K, JJ) + DERIV

                end do
            end do
        end do
!************** end PSEUDO NUMERICAL DERIVATIVES **************
    end if

end subroutine dcart2

subroutine qm2_dhc2(qm2_params, qmmm_nml, qm2_rij_eqns, qm2_struct, qmmm_struct, &
    P_left, P_right, iqm, jqm, qmitype, qmjtype, xyz_qmi, xyz_qmj, natqmi, & ! CML 7/13/12
    natqmj, iif, iil, jjf, jjl, DENER, skew)
!***********************************************************************
!
! Ross Walker (SDSC, 2006) : Do 'Pseudo' Numerical Derivatives for QM
!
! d-orbital extension,  (Taisung Lee, 2011)
!
!***********************************************************************

    use constants, only : ONE, A_TO_BOHRS, A2_TO_BOHRS2, EV_TO_KCAL
    use ElementOrbitalIndex, only : MaxValenceOrbitals, MaxValenceDimension
    use qmmm_module, only : OVERLAP_CUTOFF, qm2_structure, qm2_rij_eqns_structure
    use Rotation, only : GetRotationMatrix, Rotate2Center2Electron, RotateCore
    use qm2_fock_d, only : W2Fock_atompair
    use qmmm_struct_module, only : qmmm_struct_type
    use qm2_params_module, only : qm2_params_type
    use qmmm_nml_module, only : qmmm_nml_type

    implicit none

!Passed in
    type(qm2_params_type), intent(inout) :: qm2_params
    type(qmmm_nml_type), intent(inout) :: qmmm_nml
    type(qm2_structure), intent(inout) :: qm2_struct
    type(qmmm_struct_type), intent(inout) :: qmmm_struct
    type(qm2_rij_eqns_structure), intent(inout) :: qm2_rij_eqns
    _REAL_, intent(in) :: P_left(*), P_right(*)
    _REAL_, intent(in)  :: xyz_qmi(3), xyz_qmj(3)
    integer, intent(in) :: iqm, jqm, natqmi, natqmj, qmitype, qmjtype
    integer, intent(in) :: iif, iil, jjf, jjl
    _REAL_, intent(out) :: DENER
    logical, intent(in) :: skew

! Local
    integer :: n_atomic_orbi, n_atomic_orbj
    integer :: i_dimension, j_dimension
    integer :: i, j, k, j1, jj, i1, linear, i2, ii, j2
    integer :: firstIndexAO_i, lastIndexAO_i, firstIndexAO_j, lastIndexAO_j

    _REAL_ :: H(MaxValenceOrbitals*(MaxValenceOrbitals*2 + 1))
    _REAL_ :: F(MaxValenceOrbitals*(MaxValenceOrbitals*2 + 1))
    _REAL_ :: SHMAT(MaxValenceOrbitals, MaxValenceOrbitals)
    _REAL_ :: W(MaxValenceDimension**2)
    _REAL_ :: enuclr, ee, temp
    _REAL_ :: r2, rij, r2InAu, rijInAu, oneOverRij

    _REAL_ :: RI(22), CORE(10, 2)
    _REAL_ :: rotationMatrix(15, 45)
    _REAL_, allocatable:: WW(:, :)
    integer ::orb_loc(2, 2), KR
    logical::hasDOrbital

    !qm2_Helect2 is a function
    _REAL_ qm2_helect2        ! CML 7/13/12

    if (iif < jjf) then
        i = iif - 1
        j = jjf - iil + iif - 2
    else
        i = iif - jjl + jjf - 2
        j = jjf - 1
    end if

    firstIndexAO_i = iif - i
    lastIndexAO_i = iil - i
    firstIndexAO_j = jjf - j
    lastIndexAO_j = jjl - j

    n_atomic_orbi = lastIndexAO_i - firstIndexAO_i + 1
    n_atomic_orbj = lastIndexAO_j - firstIndexAO_j + 1

    linear = qm2_params%pascal_tri2(n_atomic_orbi + n_atomic_orbj)
    F = 0.0d0
    H = 0.0d0

! RCW: Caution, i and j reversed here.

    r2 = sum((xyz_qmj - xyz_qmi)**2)
    rij = sqrt(r2)
    rijInAu = rij*A_TO_BOHRS
    oneOverRij = one/rij
    r2InAu = r2*A2_TO_BOHRS2

    if (r2InAu < OVERLAP_CUTOFF) then

        if ((n_atomic_orbi .lt. 9) .and. (n_atomic_orbj .lt. 9)) then  ! SP case
            SHMAT = 0.0d0
            call qm2_h1elec(qm2_params, r2InAu, xyz_qmi(1), &
                xyz_qmj(1), n_atomic_orbi, n_atomic_orbj, SHMAT, &
                qmitype, qmjtype)

            I2 = 0
            do I1 = firstIndexAO_i, lastIndexAO_i
                II = qm2_params%pascal_tri1(i1) + firstIndexAO_j - 1
                I2 = I2 + 1
                J2 = 0
                JJ = MIN(I1, lastIndexAO_j)
                do J1 = firstIndexAO_j, JJ
                    II = II + 1
                    J2 = J2 + 1
                    H(II) = H(II) + SHMAT(I2, J2)
                end do
            end do

        else  ! for atoms with d orbitals

            call qm2_h1elec_d(qm2_params, qm2_struct, r2InAu, xyz_qmi(1:3), xyz_qmj(1:3), &
                n_atomic_orbi, n_atomic_orbj, &
                firstIndexAO_i, firstIndexAO_j, qmitype, qmjtype, &
                n_atomic_orbi + n_atomic_orbj, H)

        end if ! ((n_atomic_orbi.lt.9) .and. (n_atomic_orbj.lt.9))
    end if !(R2 < OVERLAP_CUTOFF)

    KR = 1
    hasDOrbital = ((n_atomic_orbi .ge. 9) .or. (n_atomic_orbj .ge. 9))
    call GetRotationMatrix(qm2_params, xyz_qmj - xyz_qmi, rotationMatrix, hasDOrbital)
    call qm2_rotate_qmqm(qmmm_nml, qm2_params, qm2_rij_eqns, qm2_struct, qmmm_struct, &
        -1, iqm, jqm, natqmi, natqmj, xyz_qmi, xyz_qmj, &
        W(KR), KR, RI, core)

    if (hasDOrbital) then   ! spd case

        i_dimension = n_atomic_orbi*(n_atomic_orbi + 1)/2
        j_dimension = n_atomic_orbj*(n_atomic_orbj + 1)/2

        allocate (ww(1:j_dimension, 1:i_dimension))
        WW = 0.0D0

        ! calculate the 2-center integrals and core-core interaction integrals
        call qm2_repp_d(qm2_params, qmmm_struct, qmitype, qmjtype, rijInAu, RI, CORE, WW, i_dimension, j_dimension, 1)

        ! put 2-center 2-electron integrals to the linearized matrix W

        k = 0
        do ii = 1, i_dimension
            do jj = 1, j_dimension
                k = k + 1
                W(k) = WW(jj, ii)
            end do
        end do

        deallocate (ww)
        call Rotate2Center2Electron(W, i_dimension, j_dimension, rotationMatrix)

    end if ! ((n_atomic_orbi.ge.9) .and. (n_atomic_orbj.ge.9))

    ! calculate the core-core contribution to the H matrix
    ii = qm2_params%pascal_tri2(firstIndexAO_i)
    jj = qm2_params%pascal_tri2(firstIndexAO_j)

    call RotateCore(firstIndexAO_i, firstIndexAO_j, &
        n_atomic_orbi, n_atomic_orbj, &
        ii, jj, core, rotationMatrix, H)

    ! put what we have now to the Fock matrix
    F(1:linear) = H(1:linear)

    ! The following is an additional fix to the problem related to the one commented
    ! below regarding UHF vs. RHF. Since W2Fock_atompair() is designed for SQM and for
    ! the ground state density matrix, it assumes that the DM, as represented in the MO
    ! basis, has 2 on the diagonal instead of 1, so the AO off-diagonal elements are also
    ! doubled. However, P_right (i.e. xi) is not created under this assumption, thanks to the
    ! adaptation from the old CEO code. The problem lies in that W2Fock_atompair() updates the F
    ! matrix with values which are HALF of what they should be. To counter this effect,
    ! F is divided by two before passing it in to the function. The function will replace
    ! the necessary values with half-magnitude values, to match the rest of the matrix.
    ! Once the function exits, the F matrix is then multipled by 2 to correct all the
    ! elements back to their correct magnitude before calculating the energy with qm2_helect2().
    ! CML 6/27/12

    F = F/2.0d0

    ! 2-center 2-electron contribution to the Fock matrix
    ! Use the same symmetric-only Coulomb contraction as the Vxi action.
    ! For a skew density, retain exchange and leave the onsite H unchanged.
    call W2Fock_atompair(W, F, P_right, n_atomic_orbj, n_atomic_orbi, &
        firstIndexAO_j, firstIndexAO_i, qmmm_struct%W2Fock_atompair_initialized, qmmm_struct%w_index, skew=skew)
    call W2Fock_atompair(W, F, P_right, n_atomic_orbi, n_atomic_orbj, &
        firstIndexAO_i, firstIndexAO_j, qmmm_struct%W2Fock_atompair_initialized, qmmm_struct%w_index, skew=skew)

    F = F*2.0d0

    ! F-H is twice the action on P_right. The existing packed weights and
    ! final factor of two give 2 <P_left, G(P_right)> for either symmetry.
    EE = qm2_helect2(n_atomic_orbi + n_atomic_orbj - 1, P_left, H, F)
    ! SQM uses only RHF, so we need to multiply by 2 for the upper triangle.
    ! If UHF is implemented in the future, we need to make sure we calculate the
    ! upper triangle of the matrix as well. CML 6/26/12

    DENER = EE*2.d0

end subroutine qm2_dhc2

function qm2_helect2(nminus, xisu, hmatrix, F)
!***********************************************************************
!
!    SUBROUTINE CALCULATES THE ELECTRONIC ENERGY OF THE SYSTEM IN EV.
!
!    ON ENTRY Nminus = NUMBER OF ATOMIC ORBITALS - 1
!             xisu = DENSITY MATRIX, PACKED, LOWER TRIANGLE.
!             hmatrix = ONE-ELECTRON MATRIX, PACKED, LOWER TRIANGLE.
!             F = TWO-ELECTRON MATRIX, PACKED, LOWER TRIANGLE.
!    ON EXIT
!        qm2_HELECT2 = ELECTRONIC ENERGY.
!
!***********************************************************************
    implicit none

    _REAL_, intent(in) :: xisu(*), hmatrix(*), F(*)
    integer, intent(in) :: nminus

    _REAL_ ed, qm2_helect2
    integer k, i, j

    ED = 0.0D00
    qm2_helect2 = 0.0D00
    K = 0
    do I = 1, nminus
        K = K + 1
        ED = ED + xisu(K)*0.5D0*(-hmatrix(K) + F(K))
        do J = 1, I
            K = K + 1
            qm2_helect2 = qm2_helect2 + xisu(K)*(-hmatrix(K) + F(K))
        end do
    end do

    K = K + 1
    ED = ED + xisu(K)*0.5D0*(-hmatrix(K) + F(K))

    qm2_helect2 = qm2_helect2 + ED

end function qm2_helect2
