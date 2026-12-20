!-----------------------------------------------------------------------
! MODULE: io_mod
!> @brief Input and output routines for the extended 2D Transient BEM
!>        solver (Potential/Heat mode and Reservoir FLOW2DB mode).
!-----------------------------------------------------------------------
module io_mod
    use data_mod
    implicit none

    character(len=80) :: JOB_TITLE

contains

    !-------------------------------------------------------------------
    !> @brief Reads problem parameters, physics mode, variable time grid,
    !>        mesh nodes, connectivity, time-varying BC codes and values,
    !>        line sources/sinks (QLINE), and internal points from
    !>        dcc_modern.dat; detects fast-path eligibility and allocates
    !>        arrays dynamically.
    !-------------------------------------------------------------------
    subroutine INPUT_DIFF()
        implicit none
        integer :: I, KN, KE, KS, IT
        integer(kind=8) :: LAG_ENTRIES
        real :: DT_REF
        real, allocatable :: VAL_TMP(:)

        read(INP, '(A)') JOB_TITLE
        read(INP, *) NE, NN, NINTER, NPI, NG, PHYS_MODE, NSRC

        if (NG < 2) NG = 8
        if (NINTER < 1) then
            write(*, '(A)') 'ERROR: NINTER must be >= 1.'
            stop 1
        end if
        if (PHYS_MODE /= 0 .and. PHYS_MODE /= 1) then
            write(*, '(A, I0)') 'ERROR: Invalid PHYS_MODE (expected 0 or 1): ', PHYS_MODE
            stop 1
        end if
        if (NSRC < 0) then
            write(*, '(A, I0)') 'ERROR: Invalid NSRC (must be >= 0): ', NSRC
            stop 1
        end if

        ! Read physical model parameters
        if (PHYS_MODE == 0) then
            read(INP, *) K_DIFF
            PERM    = 0.0
            PORO    = 1.0
            THICK   = 1.0
            COMP    = 1.0
            VISC    = 1.0
            DENS_S  = 1.0
            P_S     = 0.0
            P_INI   = 0.0
            C1_UNIT = 1.0
            AKVISC  = K_DIFF
            DEN_INI = 0.0
        else
            read(INP, *) PERM, PORO, THICK, COMP, VISC, DENS_S, P_S, P_INI, C1_UNIT
            AKVISC  = C1_UNIT * PERM / (VISC * COMP)
            K_DIFF  = AKVISC / PORO
            DEN_INI = DENS_S * exp(COMP * (P_INI - P_S))
        end if

        call allocate_arrays()

        ! Read explicit observation times TF(1:NINTER), with TF(0) = 0.0
        TF(0) = 0.0
        read(INP, *) (TF(IT), IT = 1, NINTER)
        do IT = 1, NINTER
            DT(IT) = TF(IT) - TF(IT - 1)
            if (DT(IT) <= 0.0) then
                write(*, '(A, I0, A, ES14.6, A, ES14.6)') &
                    'ERROR: Time grid TF must be strictly increasing at step ', IT, &
                    ': TF(IT-1)=', TF(IT - 1), ', TF(IT)=', TF(IT)
                stop 1
            end if
        end do

        ! Read geometric boundary node coordinates (1..NN)
        do I = 1, NN
            read(INP, *) KN, XG(KN), YG(KN)
        end do

        ! Read element connectivity (No1, No2)
        do I = 1, NE
            read(INP, *) KE, CONEC(KE, 1), CONEC(KE, 2)
        end do

        ! Read dynamic BC codes KODE(NE, NINTER) (0 = U/P fixed, 1 = Q/Flux fixed)
        do I = 1, NE
            read(INP, *) (KODE(I, IT), IT = 1, NINTER)
        end do

        ! Read prescribed boundary values for each element across NINTER time steps
        allocate(VAL_TMP(NINTER))
        do I = 1, NE
            read(INP, *) (VAL_TMP(IT), IT = 1, NINTER)
            do IT = 1, NINTER
                if (KODE(I, IT) == 0) then
                    if (PHYS_MODE == 0) then
                        FI(I, IT) = VAL_TMP(IT)
                    else
                        FI(I, IT) = PRESSURE_TO_DDEN(VAL_TMP(IT))
                    end if
                else
                    if (PHYS_MODE == 0) then
                        DFI(I, IT) = VAL_TMP(IT)
                    else
                        ! VAL_TMP(IT) is mass flux leaving reservoir (Q_mass > 0 for production)
                        DFI(I, IT) = -VAL_TMP(IT) / AKVISC
                    end if
                end if
            end do
        end do
        deallocate(VAL_TMP)

        ! Read internal line sources / sinks (QLINE)
        if (NSRC > 0) then
            do I = 1, NSRC
                read(INP, *) KS, XSRC(KS), YSRC(KS)
                read(INP, *) (QSRC(KS, IT), IT = 1, NINTER)
                if (PHYS_MODE == 0) then
                    SRC_EFF(KS, 1:NINTER) = QSRC(KS, 1:NINTER)
                else
                    ! QSRC > 0 represents extraction (producing well sink, as in FLOW2DB.FOR)
                    SRC_EFF(KS, 1:NINTER) = -QSRC(KS, 1:NINTER) / (AKVISC * THICK)
                end if
            end do
        end if

        ! Read internal point coordinates
        if (NPI > 0) then
            do I = 1, NPI
                read(INP, *) KN, XI(KN), YI(KN)
            end do
        end if

        ! Detect automatic fast path: uniform time steps and/or time-invariant KODE
        DT_REF = DT(1)
        IS_UNIFORM_DT = .true.
        do IT = 2, NINTER
            if (abs(DT(IT) - DT_REF) > 1.0e-10 * max(1.0, abs(DT_REF))) then
                IS_UNIFORM_DT = .false.
                exit
            end if
        end do

        IS_CONST_KODE = .true.
        do IT = 2, NINTER
            if (any(KODE(:, IT) /= KODE(:, 1))) then
                IS_CONST_KODE = .false.
                exit
            end if
        end do

        if (IS_UNIFORM_DT) then
            DELTA_T = DT_REF
        else
            DELTA_T = TF(NINTER) / real(NINTER)
        end if

        ! Cap lag-cache tensor at ~25M entries (~400 MB for G + H) to stay memory-safe
        LAG_ENTRIES = int(NE, 8) * int(NE, 8) * int(NINTER, 8)
        USE_LAG_CACHE = IS_UNIFORM_DT .and. (LAG_ENTRIES <= 25000000_8)

        call allocate_influence_matrices()
    end subroutine INPUT_DIFF

    !-------------------------------------------------------------------
    !> @brief Exports formatted report (dcc_modern.out), base BEM tabular
    !>        files (ubou.dat, pbou.dat, uint.dat), and (when PHYS_MODE=1)
    !>        physical reservoir files (pres_bou.dat, qmass_bou.dat,
    !>        qvol_bou.dat, pres_int.dat).
    !-------------------------------------------------------------------
    subroutine OUTPT_DIFF(ELAPSED_SEC, NTHREADS)
        implicit none
        real,    intent(in) :: ELAPSED_SEC
        integer, intent(in) :: NTHREADS
        integer :: I, IT, KN, S
        real :: P_VAL, QM_VAL, QV_VAL
        real, allocatable :: P_BOU(:,:), QM_BOU(:,:), QV_BOU(:,:), P_INT(:,:)

        write(IPR, '(A)') repeat('=', 84)
        write(IPR, '(A)') trim(JOB_TITLE)
        write(IPR, '(A)') repeat('=', 84)
        write(IPR, '(A, I6)')     ' Physics Mode (PHYS_MODE)  : ', PHYS_MODE
        write(IPR, '(A, I6)')     ' Boundary Elements (NE)    : ', NE
        write(IPR, '(A, I6)')     ' Geometric Nodes (NN)      : ', NN
        write(IPR, '(A, I6)')     ' Time Steps (NINTER)       : ', NINTER
        write(IPR, '(A, I6)')     ' Internal Points (NPI)     : ', NPI
        write(IPR, '(A, I6)')     ' Line Sources/Sinks (NSRC) : ', NSRC
        write(IPR, '(A, I6)')     ' Gauss Points (NG)         : ', NG
        if (USE_LAG_CACHE .and. IS_CONST_KODE) then
            write(IPR, '(A)')     ' Time-Marching Strategy    : UNIFORM FAST PATH (lag cache + 1 LU)'
        else if (USE_LAG_CACHE) then
            write(IPR, '(A)')     ' Time-Marching Strategy    : UNIFORM LAG CACHE + DYNAMIC KODE'
        else
            write(IPR, '(A)')     ' Time-Marching Strategy    : VARIABLE DT (O(NE^2) on-the-fly history)'
        end if
        write(IPR, '(A, I6)')     ' Matrix Builds (G/H curr)  : ', N_GH_ASSEMBLIES
        write(IPR, '(A, I6)')     ' LU Factorizations (DGETRF): ', N_LU_FACTORS
        write(IPR, '(A, ES14.6)') ' Diffusivity (K / eta)     : ', K_DIFF
        if (IS_UNIFORM_DT) then
            write(IPR, '(A, ES14.6)') ' Uniform Time Step (dt)    : ', DELTA_T
        else
            write(IPR, '(A, ES14.6, A, ES14.6)') ' Variable dt range         : ', &
                minval(DT), ' .. ', maxval(DT)
        end if
        write(IPR, '(A, ES14.6)') ' Final Time TF(NINTER)     : ', TF(NINTER)

        if (PHYS_MODE == 1) then
            write(IPR, '(A)') repeat('-', 84)
            write(IPR, '(A, ES14.6)') ' Permeability (k)          : ', PERM
            write(IPR, '(A, ES14.6)') ' Porosity (phi)            : ', PORO
            write(IPR, '(A, ES14.6)') ' Thickness (h)             : ', THICK
            write(IPR, '(A, ES14.6)') ' Compressibility (c)       : ', COMP
            write(IPR, '(A, ES14.6)') ' Viscosity (mu)            : ', VISC
            write(IPR, '(A, ES14.6)') ' Std Density (rho_s)       : ', DENS_S
            write(IPR, '(A, ES14.6)') ' Std Pressure (p_s)        : ', P_S
            write(IPR, '(A, ES14.6)') ' Initial Pressure (p_ini)  : ', P_INI
            write(IPR, '(A, ES14.6)') ' Unit Constant (C1)        : ', C1_UNIT
            write(IPR, '(A, ES14.6)') ' AKVISC = C1*k/(mu*c)      : ', AKVISC
            write(IPR, '(A, ES14.6)') ' Initial Density (rho_ini) : ', DEN_INI
        end if

        write(IPR, '(A, I6)')         ' OpenMP Threads            : ', NTHREADS
        write(IPR, '(A, F10.4, A)')   ' Wall Elapsed Time         : ', ELAPSED_SEC, ' s'
        write(IPR, '(A)') repeat('=', 84)

        if (NSRC > 0) then
            write(IPR, '(/, A)') ' Line Sources / Sinks:'
            do S = 1, NSRC
                write(IPR, '(A, I4, A, ES13.5, A, ES13.5, A)') &
                    '   Src ', S, ' at (', XSRC(S), ', ', YSRC(S), ')'
            end do
        end if

        ! Detailed step-by-step output report
        do IT = 1, NINTER
            write(IPR, '(/, A, I5, A, ES14.6, A, ES14.6)') &
                ' Step: ', IT, '   t = ', TF(IT), '   dt = ', DT(IT)
            if (PHYS_MODE == 0) then
                write(IPR, '(A)') '  Elem.      Xm          Ym      KODE        U               P'
                do I = 1, NE
                    write(IPR, '(1X, I5, 2(2X, F10.4), 2X, I4, 2(2X, ES14.6))') &
                        I, XM(I), YM(I), KODE(I, IT), FI(I, IT), DFI(I, IT)
                end do
                if (NPI > 0) then
                    write(IPR, '(A)') ' PInter.     Xi          Yi            U'
                    do KN = 1, NPI
                        write(IPR, '(1X, I5, 2(2X, F10.4), 2X, ES14.6)') &
                            KN, XI(KN), YI(KN), UPI(KN, IT)
                    end do
                end if
            else
                write(IPR, '(A)') '  Elem.      Xm          Ym     KODE      Pressure       Q_mass       Q_vol_std'
                do I = 1, NE
                    P_VAL  = DDEN_TO_PRESSURE(FI(I, IT))
                    QM_VAL = -AKVISC * DFI(I, IT)
                    QV_VAL = QM_VAL / DENS_S
                    write(IPR, '(1X, I5, 2(2X, F10.4), 2X, I3, 3(2X, ES13.5))') &
                        I, XM(I), YM(I), KODE(I, IT), P_VAL, QM_VAL, QV_VAL
                end do
                if (NPI > 0) then
                    write(IPR, '(A)') ' PInter.     Xi          Yi        Pressure         dRho'
                    do KN = 1, NPI
                        P_VAL = DDEN_TO_PRESSURE(UPI(KN, IT))
                        write(IPR, '(1X, I5, 2(2X, F10.4), 2(2X, ES14.6))') &
                            KN, XI(KN), YI(KN), P_VAL, UPI(KN, IT)
                    end do
                end if
            end if
        end do

        ! Export compact base BEM tables for Python postprocessing:
        ! ubou.dat: Xm Ym FI(t1) ... FI(t_NINTER)
        ! pbou.dat: Xm Ym DFI(t1) ... DFI(t_NINTER)
        ! uint.dat: Xi Yi UPI(t1) ... UPI(t_NINTER)
        do I = 1, NE
            write(IP1, '(*(ES22.14, 1X))') XM(I), YM(I), (FI(I, IT), IT = 1, NINTER)
            write(IP2, '(*(ES22.14, 1X))') XM(I), YM(I), (DFI(I, IT), IT = 1, NINTER)
        end do

        if (NPI > 0) then
            do KN = 1, NPI
                write(IP3, '(*(ES22.14, 1X))') XI(KN), YI(KN), (UPI(KN, IT), IT = 1, NINTER)
            end do
        end if

        ! Export reconverted physical reservoir tables when PHYS_MODE == 1
        if (PHYS_MODE == 1) then
            allocate(P_BOU(NE, NINTER), QM_BOU(NE, NINTER), QV_BOU(NE, NINTER))
            do IT = 1, NINTER
                do I = 1, NE
                    P_BOU(I, IT)  = DDEN_TO_PRESSURE(FI(I, IT))
                    QM_BOU(I, IT) = -AKVISC * DFI(I, IT)
                    QV_BOU(I, IT) = QM_BOU(I, IT) / DENS_S
                end do
            end do

            open(IP4, file='pres_bou.dat',  status='REPLACE', action='WRITE')
            open(IP5, file='qmass_bou.dat', status='REPLACE', action='WRITE')
            open(IP6, file='qvol_bou.dat',  status='REPLACE', action='WRITE')
            do I = 1, NE
                write(IP4, '(*(ES22.14, 1X))') XM(I), YM(I), (P_BOU(I, IT),  IT = 1, NINTER)
                write(IP5, '(*(ES22.14, 1X))') XM(I), YM(I), (QM_BOU(I, IT), IT = 1, NINTER)
                write(IP6, '(*(ES22.14, 1X))') XM(I), YM(I), (QV_BOU(I, IT), IT = 1, NINTER)
            end do
            close(IP4)
            close(IP5)
            close(IP6)
            deallocate(P_BOU, QM_BOU, QV_BOU)

            if (NPI > 0) then
                allocate(P_INT(NPI, NINTER))
                do IT = 1, NINTER
                    do KN = 1, NPI
                        P_INT(KN, IT) = DDEN_TO_PRESSURE(UPI(KN, IT))
                    end do
                end do
                open(IP7, file='pres_int.dat', status='REPLACE', action='WRITE')
                do KN = 1, NPI
                    write(IP7, '(*(ES22.14, 1X))') XI(KN), YI(KN), (P_INT(KN, IT), IT = 1, NINTER)
                end do
                close(IP7)
                deallocate(P_INT)
            end if
        end if
    end subroutine OUTPT_DIFF

end module io_mod
