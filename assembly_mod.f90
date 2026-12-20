!-----------------------------------------------------------------------
! MODULE: assembly_mod
!> @brief Parallel OpenMP assembly of BEM transient influence matrices,
!>        variable time-stepping with automatic uniform fast path,
!>        dynamic BC switching, internal line sources/sinks (QLINE),
!>        and internal point evaluation with sinh transformation.
!-----------------------------------------------------------------------
module assembly_mod
    use data_mod
    use solver_mod
    implicit none

contains

    !-------------------------------------------------------------------
    !> @brief Computes NPG-point Gauss-Legendre nodes QSI and weights W
    !>        on [-1, 1] in double precision.
    !-------------------------------------------------------------------
    subroutine GAUSS_LEGENDRE(NPG, QSI, W)
        implicit none
        integer, intent(in)  :: NPG
        real,    intent(out) :: QSI(NPG), W(NPG)

        real, parameter :: TOL = 1.0e-14
        integer :: I, J, M
        real :: Z, Z1, P1, P2, P3, PP

        M = (NPG + 1) / 2
        do I = 1, M
            Z = cos(PI * (real(I) - 0.25) / (real(NPG) + 0.5))
            do
                P1 = 1.0
                P2 = 0.0
                do J = 1, NPG
                    P3 = P2
                    P2 = P1
                    P1 = ((2.0 * real(J) - 1.0) * Z * P2 - (real(J) - 1.0) * P3) / real(J)
                end do
                PP = real(NPG) * (Z * P1 - P2) / (Z * Z - 1.0)
                Z1 = Z
                Z  = Z1 - P1 / PP
                if (abs(Z - Z1) < TOL) exit
            end do
            QSI(I)           = -Z
            QSI(NPG + 1 - I) =  Z
            W(I)             = 2.0 / ((1.0 - Z * Z) * PP * PP)
            W(NPG + 1 - I)   = W(I)
        end do
    end subroutine GAUSS_LEGENDRE

    !-------------------------------------------------------------------
    !> @brief Exponential integral function E1(AF) using Abramowitz &
    !>        Stegun polynomial/rational approximations in double precision.
    !-------------------------------------------------------------------
    pure real function EXPI(AF)
        implicit none
        real, intent(in) :: AF

        real, parameter :: C1  = 0.57721566,   C2  = 0.99999193
        real, parameter :: C3  = 0.24991055,   C4  = 0.05519968
        real, parameter :: C5  = 0.00976004,   C6  = 0.00107857
        real, parameter :: C7  = 8.5733287401, C8  = 18.0590169730
        real, parameter :: C9  = 8.6347608925, C10 = 0.2677737343
        real, parameter :: C11 = 9.5733223454, C12 = 25.6329561486
        real, parameter :: C13 = 21.0996530827, C14 = 3.9584969228

        if (AF > 199.0) then
            EXPI = 0.0
        else if (AF <= 1.0) then
            EXPI = -C1 + C2*AF - C3*AF**2 + C4*AF**3 - C5*AF**4 + C6*AF**5 - log(AF)
        else
            EXPI = (AF**4 + C7*AF**3 + C8*AF**2 + C9*AF + C10) / &
                   ((AF**4 + C11*AF**3 + C12*AF**2 + C13*AF + C14) * AF * exp(AF))
        end if
    end function EXPI

    !-------------------------------------------------------------------
    !> @brief Smooth part E1s(AF) = E1(AF) + ln(AF) used for analytic
    !>        logarithmic singularity extraction on self-elements.
    !-------------------------------------------------------------------
    pure real function E1S(AF)
        implicit none
        real, intent(in) :: AF

        real, parameter :: C1  = 0.57721566,   C2  = 0.99999193
        real, parameter :: C3  = 0.24991055,   C4  = 0.05519968
        real, parameter :: C5  = 0.00976004,   C6  = 0.00107857
        real, parameter :: C7  = 8.5733287401, C8  = 18.0590169730
        real, parameter :: C9  = 8.6347608925, C10 = 0.2677737343
        real, parameter :: C11 = 9.5733223454, C12 = 25.6329561486
        real, parameter :: C13 = 21.0996530827, C14 = 3.9584969228

        if (AF > 199.0) then
            E1S = log(AF)
        else if (AF <= 1.0) then
            E1S = -C1 + C2*AF - C3*AF**2 + C4*AF**3 - C5*AF**4 + C6*AF**5
        else
            E1S = (AF**4 + C7*AF**3 + C8*AF**2 + C9*AF + C10) / &
                  ((AF**4 + C11*AF**3 + C12*AF**2 + C13*AF + C14) * AF * exp(AF)) &
                  + log(AF)
        end if
    end function E1S

    !-------------------------------------------------------------------
    !> @brief Exact closed-form integral of E1(s^2 / (4*K*tau)) / (4*pi)
    !>        over a straight constant element [-L/2, L/2], used when
    !>        a_max = (L/2)^2 / (4*K*tau) > 1 (very small logarithmic dt).
    !-------------------------------------------------------------------
    pure real function SELF_G_EXACT(L_EL, TAU)
        implicit none
        real, intent(in) :: L_EL, TAU
        real :: A_MAX, SQRT_A

        if (K_DIFF * TAU <= 1.0e-30) then
            SELF_G_EXACT = 0.0
            return
        end if

        A_MAX  = (0.5 * L_EL)**2 / (4.0 * K_DIFF * TAU)
        SQRT_A = sqrt(A_MAX)
        SELF_G_EXACT = (L_EL / (4.0 * PI)) * &
                       (EXPI(A_MAX) + (sqrt(PI) / SQRT_A) * erf(SQRT_A))
    end function SELF_G_EXACT

    !-------------------------------------------------------------------
    !> @brief Hyperbolic sine (sinh) coordinate transformation
    !>        (Johnston & Elliott, 2005) for near-singular element integrals.
    !-------------------------------------------------------------------
    pure subroutine SINHTRANS(U, A_IN, B_IN, XI_OUT, JT)
        implicit none
        real, intent(in)  :: U, A_IN, B_IN
        real, intent(out) :: XI_OUT, JT
        real :: B, MI, ETA

        B = max(B_IN, 1.0e-8)
        MI     = 0.5 * (asinh((1.0 + A_IN) / B) + asinh((1.0 - A_IN) / B))
        ETA    = 0.5 * (asinh((1.0 + A_IN) / B) - asinh((1.0 - A_IN) / B))
        XI_OUT = A_IN + B * sinh(MI * U - ETA)
        JT     = B * MI * cosh(MI * U - ETA)
    end subroutine SINHTRANS

    !-------------------------------------------------------------------
    !> @brief Evaluates accumulated contribution of all internal line
    !>        sources/sinks (QLINE) at point (XP, YP) at time step IT.
    !-------------------------------------------------------------------
    pure real function EVAL_LINE_SOURCES(XP, YP, IT)
        implicit none
        real,    intent(in) :: XP, YP
        integer, intent(in) :: IT
        integer :: S, M
        real :: R2, TA1, TA2, A1, A2, E1_1, E1_2, SUM_VAL

        SUM_VAL = 0.0
        do S = 1, NSRC
            R2 = (XP - XSRC(S))**2 + (YP - YSRC(S))**2
            if (R2 <= 1.0e-24) cycle
            do M = 1, IT
                if (abs(SRC_EFF(S, M)) <= 1.0e-30) cycle
                TA1  = TF(IT) - TF(M - 1)
                A1   = R2 / (4.0 * K_DIFF * TA1)
                E1_1 = EXPI(A1)
                if (M == IT) then
                    E1_2 = 0.0
                else
                    TA2  = TF(IT) - TF(M)
                    A2   = R2 / (4.0 * K_DIFF * TA2)
                    E1_2 = EXPI(A2)
                end if
                SUM_VAL = SUM_VAL + SRC_EFF(S, M) * (E1_1 - E1_2) / (4.0 * PI)
            end do
        end do
        EVAL_LINE_SOURCES = SUM_VAL
    end function EVAL_LINE_SOURCES

    !-------------------------------------------------------------------
    !> @brief Precomputes element midpoints, lengths, and outward unit
    !>        normals. (TF(0:NINTER) and DT(1:NINTER) are set in INPUT_DIFF.)
    !-------------------------------------------------------------------
    subroutine PRECOMPUTE_GEOMETRY()
        implicit none
        integer :: J, NO1, NO2
        real :: DX, DY, L_J

        do J = 1, NE
            NO1 = CONEC(J, 1)
            NO2 = CONEC(J, 2)
            DX = XG(NO2) - XG(NO1)
            DY = YG(NO2) - YG(NO1)
            L_J = sqrt(DX*DX + DY*DY)
            XM(J)     = 0.5 * (XG(NO1) + XG(NO2))
            YM(J)     = 0.5 * (YG(NO1) + YG(NO2))
            EL_LEN(J) = L_J
            NX_VEC(J) =  DY / L_J
            NY_VEC(J) = -DX / L_J
        end do
    end subroutine PRECOMPUTE_GEOMETRY

    !-------------------------------------------------------------------
    !> @brief Precomputes Gauss-Legendre points on every boundary element.
    !-------------------------------------------------------------------
    subroutine PRECOMPUTE_GAUSS_POINTS(QSI, XK_ALL, YK_ALL)
        implicit none
        real, intent(in)  :: QSI(NG)
        real, intent(out) :: XK_ALL(NG, NE), YK_ALL(NG, NE)
        integer :: J, I1, NO1, NO2
        real :: N1, N2

        do J = 1, NE
            NO1 = CONEC(J, 1)
            NO2 = CONEC(J, 2)
            do I1 = 1, NG
                N1 = 0.5 * (1.0 - QSI(I1))
                N2 = 0.5 * (1.0 + QSI(I1))
                XK_ALL(I1, J) = N1 * XG(NO1) + N2 * XG(NO2)
                YK_ALL(I1, J) = N1 * YG(NO1) + N2 * YG(NO2)
            end do
        end do
    end subroutine PRECOMPUTE_GAUSS_POINTS

    !-------------------------------------------------------------------
    !> @brief Computes current-step influence pair (G_IJ, H_IJ) for a
    !>        collocation node I and field element J with step size DT_M.
    !>        Preserves analytic logarithmic singularity extraction
    !>        E1(a) = E1s(a) - ln(a) on I == J (with exact closed-form
    !>        fallback when a_max > 1 for ultra-small logarithmic dt).
    !-------------------------------------------------------------------
    pure subroutine PAIR_GH_CURRENT(I, J, HALF_LEN, DT_M, R2_ARR, DN_ARR, W, G1, H1)
        implicit none
        integer, intent(in)  :: I, J
        real,    intent(in)  :: HALF_LEN, DT_M
        real,    intent(in)  :: R2_ARR(NG), DN_ARR(NG), W(NG)
        real,    intent(out) :: G1, H1

        integer :: I1
        real :: A1, A_MAX, IU, IQ, G1R, INV_4KDT, R2

        INV_4KDT = 1.0 / (4.0 * K_DIFF * DT_M)

        if (I == J) then
            H1 = 0.5
            A_MAX = (HALF_LEN * HALF_LEN) * INV_4KDT
            if (A_MAX <= 1.0) then
                G1 = 0.0
                do I1 = 1, NG
                    A1 = R2_ARR(I1) * INV_4KDT
                    IU = E1S(A1) / (4.0 * PI)
                    G1 = G1 + IU * W(I1) * HALF_LEN
                end do
                G1R = EL_LEN(J) * (log(HALF_LEN) - 1.0 &
                      - 0.5 * log(4.0 * K_DIFF * DT_M)) / (2.0 * PI)
                G1 = G1 - G1R
            else
                G1 = SELF_G_EXACT(EL_LEN(J), DT_M)
            end if
        else
            G1 = 0.0
            H1 = 0.0
            do I1 = 1, NG
                R2 = R2_ARR(I1)
                A1 = R2 * INV_4KDT
                IU = EXPI(A1) / (4.0 * PI)
                if (R2 > 1.0e-24 .and. A1 < 200.0) then
                    IQ = DN_ARR(I1) * exp(-A1) / (2.0 * PI * R2)
                else
                    IQ = 0.0
                end if
                G1 = G1 + IU * W(I1) * HALF_LEN
                H1 = H1 + IQ * W(I1) * HALF_LEN
            end do
        end if
    end subroutine PAIR_GH_CURRENT

    !-------------------------------------------------------------------
    !> @brief Computes past-step influence pair (G_IJ, H_IJ) for a
    !>        collocation node I and field element J with elapsed lags
    !>        TA1 = t_M - t_{m-1} > TA2 = t_M - t_m > 0.
    !-------------------------------------------------------------------
    pure subroutine PAIR_GH_PAST(I, J, HALF_LEN, TA1, TA2, R2_ARR, DN_ARR, W, G1, H1)
        implicit none
        integer, intent(in)  :: I, J
        real,    intent(in)  :: HALF_LEN, TA1, TA2
        real,    intent(in)  :: R2_ARR(NG), DN_ARR(NG), W(NG)
        real,    intent(out) :: G1, H1

        integer :: I1
        real :: A1, A2, A2_MAX, IU, IQ, R2, E1_EXP, E2_EXP
        real :: INV_4K1, INV_4K2

        INV_4K1 = 1.0 / (4.0 * K_DIFF * TA1)
        INV_4K2 = 1.0 / (4.0 * K_DIFF * TA2)

        if (I == J) then
            H1 = 0.0
            A2_MAX = (HALF_LEN * HALF_LEN) * INV_4K2
            if (A2_MAX <= 1.0) then
                G1 = 0.0
                do I1 = 1, NG
                    A1 = R2_ARR(I1) * INV_4K1
                    A2 = R2_ARR(I1) * INV_4K2
                    IU = (EXPI(A1) - EXPI(A2)) / (4.0 * PI)
                    G1 = G1 + IU * W(I1) * HALF_LEN
                end do
            else
                G1 = SELF_G_EXACT(EL_LEN(J), TA1) - SELF_G_EXACT(EL_LEN(J), TA2)
            end if
        else
            G1 = 0.0
            H1 = 0.0
            do I1 = 1, NG
                R2 = R2_ARR(I1)
                A1 = R2 * INV_4K1
                A2 = R2 * INV_4K2
                IU = (EXPI(A1) - EXPI(A2)) / (4.0 * PI)
                if (R2 > 1.0e-24) then
                    if (A1 < 200.0) then
                        E1_EXP = exp(-A1)
                    else
                        E1_EXP = 0.0
                    end if
                    if (A2 < 200.0) then
                        E2_EXP = exp(-A2)
                    else
                        E2_EXP = 0.0
                    end if
                    IQ = DN_ARR(I1) * (E1_EXP - E2_EXP) / (2.0 * PI * R2)
                else
                    IQ = 0.0
                end if
                G1 = G1 + IU * W(I1) * HALF_LEN
                H1 = H1 + IQ * W(I1) * HALF_LEN
            end do
        end if
    end subroutine PAIR_GH_PAST

    !-------------------------------------------------------------------
    !> @brief Fast-path lag-cached assembly of G(:,:,1:NINTER) and
    !>        H(:,:,1:NINTER) when all time steps are uniform.
    !-------------------------------------------------------------------
    subroutine MATGH()
        implicit none
        real, allocatable :: QSI(:), W(:), XK_ALL(:,:), YK_ALL(:,:)
        real, allocatable :: R2_ARR(:), DN_ARR(:)
        real :: RX, RY, HALF_LEN, G1, H1, TA1, TA2
        integer :: I, J, LAG, I1

        allocate(QSI(NG), W(NG))
        allocate(XK_ALL(NG, NE), YK_ALL(NG, NE))

        call GAUSS_LEGENDRE(NG, QSI, W)
        call PRECOMPUTE_GAUSS_POINTS(QSI, XK_ALL, YK_ALL)

        !$omp parallel default(shared) private(J, I, LAG, I1, RX, RY, &
        !$omp        R2_ARR, DN_ARR, HALF_LEN, G1, H1, TA1, TA2)
        allocate(R2_ARR(NG), DN_ARR(NG))

        !$omp do collapse(2) schedule(dynamic)
        do J = 1, NE
            do I = 1, NE
                HALF_LEN = 0.5 * EL_LEN(J)
                do I1 = 1, NG
                    RX = XK_ALL(I1, J) - XM(I)
                    RY = YK_ALL(I1, J) - YM(I)
                    R2_ARR(I1) = RX*RX + RY*RY
                    DN_ARR(I1) = -(RX * NX_VEC(J) + RY * NY_VEC(J))
                end do

                ! Lag 1: current time step (tau_1 = DELTA_T, tau_2 = 0)
                call PAIR_GH_CURRENT(I, J, HALF_LEN, DELTA_T, R2_ARR, DN_ARR, W, G1, H1)
                G(I, J, 1) = G1
                H(I, J, 1) = H1

                ! Lags 2..NINTER: past time steps
                do LAG = 2, NINTER
                    TA1 = real(LAG) * DELTA_T
                    TA2 = real(LAG - 1) * DELTA_T
                    call PAIR_GH_PAST(I, J, HALF_LEN, TA1, TA2, R2_ARR, DN_ARR, W, G1, H1)
                    G(I, J, LAG) = G1
                    H(I, J, LAG) = H1
                end do
            end do
        end do
        !$omp end do

        deallocate(R2_ARR, DN_ARR)
        !$omp end parallel

        N_GH_ASSEMBLIES = 1
        deallocate(QSI, W, XK_ALL, YK_ALL)
    end subroutine MATGH

    !-------------------------------------------------------------------
    !> @brief Parallel assembly of current-step matrices G_CURR(NE,NE)
    !>        and H_CURR(NE,NE) for an arbitrary time step size DT_M.
    !-------------------------------------------------------------------
    subroutine ASSEMBLE_GH_CURR(DT_M, W, XK_ALL, YK_ALL)
        implicit none
        real, intent(in) :: DT_M, W(NG), XK_ALL(NG, NE), YK_ALL(NG, NE)
        real, allocatable :: R2_ARR(:), DN_ARR(:)
        real :: RX, RY, HALF_LEN, G1, H1
        integer :: I, J, I1

        !$omp parallel default(shared) private(J, I, I1, RX, RY, &
        !$omp        R2_ARR, DN_ARR, HALF_LEN, G1, H1)
        allocate(R2_ARR(NG), DN_ARR(NG))

        !$omp do collapse(2) schedule(dynamic)
        do J = 1, NE
            do I = 1, NE
                HALF_LEN = 0.5 * EL_LEN(J)
                do I1 = 1, NG
                    RX = XK_ALL(I1, J) - XM(I)
                    RY = YK_ALL(I1, J) - YM(I)
                    R2_ARR(I1) = RX*RX + RY*RY
                    DN_ARR(I1) = -(RX * NX_VEC(J) + RY * NY_VEC(J))
                end do
                call PAIR_GH_CURRENT(I, J, HALF_LEN, DT_M, R2_ARR, DN_ARR, W, G1, H1)
                G_CURR(I, J) = G1
                H_CURR(I, J) = H1
            end do
        end do
        !$omp end do

        deallocate(R2_ARR, DN_ARR)
        !$omp end parallel

        N_GH_ASSEMBLIES = N_GH_ASSEMBLIES + 1
    end subroutine ASSEMBLE_GH_CURR

    !-------------------------------------------------------------------
    !> @brief Accumulates the transient history RHS on-the-fly in O(NE^2)
    !>        memory for step IT > 1 with arbitrary variable time steps
    !>        TF(0:NINTER), parallelized over rows I with OpenMP.
    !-------------------------------------------------------------------
    subroutine ACCUMULATE_HISTORY_RHS(IT, W, XK_ALL, YK_ALL, RHS_HIST)
        implicit none
        integer, intent(in)  :: IT
        real,    intent(in)  :: W(NG), XK_ALL(NG, NE), YK_ALL(NG, NE)
        real,    intent(out) :: RHS_HIST(NE)

        real, allocatable :: R2_ARR(:), DN_ARR(:)
        real :: RX, RY, HALF_LEN, G1, H1, TA1, TA2, ACC_I
        integer :: I, J, M, I1

        !$omp parallel default(shared) private(I, J, M, I1, RX, RY, &
        !$omp        R2_ARR, DN_ARR, HALF_LEN, G1, H1, TA1, TA2, ACC_I)
        allocate(R2_ARR(NG), DN_ARR(NG))

        !$omp do schedule(dynamic)
        do I = 1, NE
            ACC_I = 0.0
            do J = 1, NE
                HALF_LEN = 0.5 * EL_LEN(J)
                do I1 = 1, NG
                    RX = XK_ALL(I1, J) - XM(I)
                    RY = YK_ALL(I1, J) - YM(I)
                    R2_ARR(I1) = RX*RX + RY*RY
                    DN_ARR(I1) = -(RX * NX_VEC(J) + RY * NY_VEC(J))
                end do

                do M = 1, IT - 1
                    TA1 = TF(IT) - TF(M - 1)
                    TA2 = TF(IT) - TF(M)
                    call PAIR_GH_PAST(I, J, HALF_LEN, TA1, TA2, R2_ARR, DN_ARR, W, G1, H1)
                    ACC_I = ACC_I - H1 * FI(J, M) + G1 * DFI(J, M)
                end do
            end do
            RHS_HIST(I) = ACC_I
        end do
        !$omp end do

        deallocate(R2_ARR, DN_ARR)
        !$omp end parallel
    end subroutine ACCUMULATE_HISTORY_RHS

    !-------------------------------------------------------------------
    !> @brief Assembles system matrices C_MAT (unknowns) and B_MAT
    !>        (prescribed) from current-step G_MAT/H_MAT according to
    !>        KODE_STEP(1:NE) and computes LU factorization via DGETRF.
    !-------------------------------------------------------------------
    subroutine BUILD_AND_FACTOR_SYSTEM(G_MAT, H_MAT, KODE_STEP)
        implicit none
        real,    intent(in) :: G_MAT(NE, NE), H_MAT(NE, NE)
        integer, intent(in) :: KODE_STEP(NE)
        integer :: J

        do J = 1, NE
            if (KODE_STEP(J) == 0) then
                C_MAT(:, J) = -G_MAT(:, J)
                B_MAT(:, J) = -H_MAT(:, J)
            else
                C_MAT(:, J) =  H_MAT(:, J)
                B_MAT(:, J) =  G_MAT(:, J)
            end if
        end do

        A_MAT = C_MAT
        call FACTOR_SYSTEM(NE, A_MAT, NE, IPIV, IPR)
        N_LU_FACTORS = N_LU_FACTORS + 1
    end subroutine BUILD_AND_FACTOR_SYSTEM

    !-------------------------------------------------------------------
    !> @brief Time-marching BEM driver supporting:
    !>        1. Uniform fast path (lag-cached G/H + LU reuse when KODE static)
    !>        2. Variable time steps (on-the-fly O(NE^2) OpenMP history)
    !>        3. Dynamic BC switching KODE(NE, NINTER) with lazy LU refactoring
    !>        4. Internal line sources/sinks (QLINE) accumulated over 1..IT.
    !-------------------------------------------------------------------
    subroutine SOLVE_TRANSIENT()
        implicit none
        integer :: I, IT, IT1, L
        logical :: DT_CHANGED, KODE_CHANGED
        real, allocatable :: QSI(:), W(:), XK_ALL(:,:), YK_ALL(:,:), RHS_HIST(:)

        if (USE_LAG_CACHE) then
            ! --- Uniform time step path (lag-cached G and H) ---
            do IT = 1, NINTER
                KODE_CHANGED = (IT == 1)
                if (.not. KODE_CHANGED) then
                    KODE_CHANGED = any(KODE(:, IT) /= KODE(:, IT - 1))
                end if

                if (KODE_CHANGED) then
                    call BUILD_AND_FACTOR_SYSTEM(G(:, :, 1), H(:, :, 1), KODE(:, IT))
                end if

                do I = 1, NE
                    if (KODE(I, IT) == 0) then
                        VPR(I) = FI(I, IT)
                    else
                        VPR(I) = DFI(I, IT)
                    end if
                end do

                RHS = matmul(B_MAT, VPR)

                ! Lag-based history convolution
                if (IT > 1) then
                    IT1 = IT + 1
                    do L = 2, IT
                        RHS = RHS - matmul(H(:, :, L), FI(:, IT1 - L)) &
                                  + matmul(G(:, :, L), DFI(:, IT1 - L))
                    end do
                end if

                ! Line sources / sinks contribution
                if (NSRC > 0) then
                    do I = 1, NE
                        RHS(I) = RHS(I) + EVAL_LINE_SOURCES(XM(I), YM(I), IT)
                    end do
                end if

                call SOLVE_FACTORED(NE, A_MAT, NE, IPIV, RHS, IPR)

                do I = 1, NE
                    if (KODE(I, IT) == 0) then
                        DFI(I, IT) = RHS(I)
                    else
                        FI(I, IT)  = RHS(I)
                    end if
                end do
            end do
        else
            ! --- General variable time-step path (O(NE^2) memory) ---
            allocate(QSI(NG), W(NG))
            allocate(XK_ALL(NG, NE), YK_ALL(NG, NE))
            allocate(RHS_HIST(NE))

            call GAUSS_LEGENDRE(NG, QSI, W)
            call PRECOMPUTE_GAUSS_POINTS(QSI, XK_ALL, YK_ALL)

            do IT = 1, NINTER
                if (IT == 1) then
                    DT_CHANGED   = .true.
                    KODE_CHANGED = .true.
                else
                    DT_CHANGED = abs(DT(IT) - DT(IT - 1)) > 1.0e-10 * max(1.0, abs(DT(IT)))
                    KODE_CHANGED = any(KODE(:, IT) /= KODE(:, IT - 1))
                end if

                if (DT_CHANGED) then
                    call ASSEMBLE_GH_CURR(DT(IT), W, XK_ALL, YK_ALL)
                end if

                if (DT_CHANGED .or. KODE_CHANGED) then
                    call BUILD_AND_FACTOR_SYSTEM(G_CURR, H_CURR, KODE(:, IT))
                end if

                do I = 1, NE
                    if (KODE(I, IT) == 0) then
                        VPR(I) = FI(I, IT)
                    else
                        VPR(I) = DFI(I, IT)
                    end if
                end do

                RHS = matmul(B_MAT, VPR)

                ! On-the-fly OpenMP history accumulation for m = 1..IT-1
                if (IT > 1) then
                    call ACCUMULATE_HISTORY_RHS(IT, W, XK_ALL, YK_ALL, RHS_HIST)
                    RHS = RHS + RHS_HIST
                end if

                ! Line sources / sinks contribution
                if (NSRC > 0) then
                    do I = 1, NE
                        RHS(I) = RHS(I) + EVAL_LINE_SOURCES(XM(I), YM(I), IT)
                    end do
                end if

                call SOLVE_FACTORED(NE, A_MAT, NE, IPIV, RHS, IPR)

                do I = 1, NE
                    if (KODE(I, IT) == 0) then
                        DFI(I, IT) = RHS(I)
                    else
                        FI(I, IT)  = RHS(I)
                    end if
                end do
            end do

            deallocate(QSI, W, XK_ALL, YK_ALL, RHS_HIST)
        end if
    end subroutine SOLVE_TRANSIENT

    !-------------------------------------------------------------------
    !> @brief Evaluates solution UPI(1:NPI, 1:NINTER) at all internal
    !>        points in parallel using OpenMP, with Johnston & Elliott
    !>        (2005) sinh transformation for near-boundary points and
    !>        internal line source/sink superposition.
    !-------------------------------------------------------------------
    subroutine PTINT()
        implicit none
        real, allocatable :: QSI(:), W(:)
        integer :: KN

        if (NPI <= 0) return

        allocate(QSI(NG), W(NG))
        call GAUSS_LEGENDRE(NG, QSI, W)

        !$omp parallel do default(shared) private(KN) schedule(dynamic)
        do KN = 1, NPI
            call EVAL_INTERNAL_POINT(KN, QSI, W)
        end do
        !$omp end parallel do

        deallocate(QSI, W)
    end subroutine PTINT

    !-------------------------------------------------------------------
    !> @brief Computes transient potential / density variation history for
    !>        a single internal point KN across all time steps TF(1:NINTER).
    !-------------------------------------------------------------------
    subroutine EVAL_INTERNAL_POINT(KN, QSI, W)
        implicit none
        integer, intent(in) :: KN
        real,    intent(in) :: QSI(NG), W(NG)

        real :: GPI_J(NINTER), HPI_J(NINTER)
        real :: R2_LOC(NG), DN_LOC(NG), WEFF_LOC(NG)
        real :: XP, YP, X1, Y1, X2, Y2, DX, DY, L_J, L2, HALF_LEN
        real :: XI_PROJ, XI_CLAMP, PSX, PSY, XC, YC, D_PERP, D_SEG
        real :: A_SINH, B_SINH, XI_G, JT
        real :: X_INT, Y_INT, RX, RY, R2, A1, A2, TA1, TA2
        real :: IU, IQ, G1, H1, E1_EXP, E2_EXP, ACC_U
        real :: INV_4K1, INV_4K2
        integer :: J, IT, IT1, L, M, I1, NO1, NO2
        logical :: USE_SINH

        XP = XI(KN)
        YP = YI(KN)
        UPI(KN, :) = 0.0

        do J = 1, NE
            NO1 = CONEC(J, 1)
            NO2 = CONEC(J, 2)
            X1 = XG(NO1); Y1 = YG(NO1)
            X2 = XG(NO2); Y2 = YG(NO2)
            DX = X2 - X1
            DY = Y2 - Y1
            L2 = DX*DX + DY*DY
            L_J = EL_LEN(J)
            HALF_LEN = 0.5 * L_J

            ! Distance from internal point to element J for near-singularity check
            XI_PROJ  = 2.0 * ((XP - X1) * DX + (YP - Y1) * DY) / L2 - 1.0
            XI_CLAMP = min(max(XI_PROJ, -1.0), 1.0)
            XC = 0.5 * (1.0 - XI_CLAMP) * X1 + 0.5 * (1.0 + XI_CLAMP) * X2
            YC = 0.5 * (1.0 - XI_CLAMP) * Y1 + 0.5 * (1.0 + XI_CLAMP) * Y2
            D_SEG = sqrt((XC - XP)**2 + (YC - YP)**2)

            USE_SINH = (D_SEG < 1.5 * L_J)
            if (USE_SINH) then
                if (abs(XI_PROJ) <= 1.2) then
                    PSX = 0.5 * (1.0 - XI_PROJ) * X1 + 0.5 * (1.0 + XI_PROJ) * X2
                    PSY = 0.5 * (1.0 - XI_PROJ) * Y1 + 0.5 * (1.0 + XI_PROJ) * Y2
                    D_PERP = sqrt((PSX - XP)**2 + (PSY - YP)**2)
                    A_SINH = XI_PROJ
                    B_SINH = max(2.0 * D_PERP / L_J, 1.0e-6)
                else
                    A_SINH = XI_CLAMP
                    B_SINH = max(2.0 * D_SEG / L_J, 1.0e-6)
                end if
            end if

            ! Precompute quadrature points, weights, R^2, and DN ONCE per element J
            do I1 = 1, NG
                if (USE_SINH) then
                    call SINHTRANS(QSI(I1), A_SINH, B_SINH, XI_G, JT)
                    WEFF_LOC(I1) = W(I1) * JT * HALF_LEN
                else
                    XI_G         = QSI(I1)
                    WEFF_LOC(I1) = W(I1) * HALF_LEN
                end if

                X_INT = 0.5 * (1.0 - XI_G) * X1 + 0.5 * (1.0 + XI_G) * X2
                Y_INT = 0.5 * (1.0 - XI_G) * Y1 + 0.5 * (1.0 + XI_G) * Y2

                RX = X_INT - XP
                RY = Y_INT - YP
                R2_LOC(I1) = RX*RX + RY*RY
                DN_LOC(I1) = -(RX * NX_VEC(J) + RY * NY_VEC(J))
            end do

            if (IS_UNIFORM_DT) then
                ! Uniform time-step fast path: compute lag-dependent integrals once
                ! Lag 1 (current step)
                INV_4K1 = 1.0 / (4.0 * K_DIFF * DELTA_T)
                G1 = 0.0
                H1 = 0.0
                do I1 = 1, NG
                    R2 = R2_LOC(I1)
                    A1 = R2 * INV_4K1
                    IU = EXPI(A1) / (4.0 * PI)
                    if (R2 > 1.0e-24 .and. A1 < 200.0) then
                        IQ = DN_LOC(I1) * exp(-A1) / (2.0 * PI * R2)
                    else
                        IQ = 0.0
                    end if
                    G1 = G1 + IU * WEFF_LOC(I1)
                    H1 = H1 + IQ * WEFF_LOC(I1)
                end do
                GPI_J(1) = G1
                HPI_J(1) = H1

                ! Lags 2..NINTER
                do L = 2, NINTER
                    TA1 = real(L) * DELTA_T
                    TA2 = real(L - 1) * DELTA_T
                    INV_4K1 = 1.0 / (4.0 * K_DIFF * TA1)
                    INV_4K2 = 1.0 / (4.0 * K_DIFF * TA2)
                    G1 = 0.0
                    H1 = 0.0
                    do I1 = 1, NG
                        R2 = R2_LOC(I1)
                        A1 = R2 * INV_4K1
                        A2 = R2 * INV_4K2
                        IU = (EXPI(A1) - EXPI(A2)) / (4.0 * PI)
                        if (R2 > 1.0e-24) then
                            if (A1 < 200.0) then
                                E1_EXP = exp(-A1)
                            else
                                E1_EXP = 0.0
                            end if
                            if (A2 < 200.0) then
                                E2_EXP = exp(-A2)
                            else
                                E2_EXP = 0.0
                            end if
                            IQ = DN_LOC(I1) * (E1_EXP - E2_EXP) / (2.0 * PI * R2)
                        else
                            IQ = 0.0
                        end if
                        G1 = G1 + IU * WEFF_LOC(I1)
                        H1 = H1 + IQ * WEFF_LOC(I1)
                    end do
                    GPI_J(L) = G1
                    HPI_J(L) = H1
                end do

                do IT = 1, NINTER
                    IT1 = IT + 1
                    ACC_U = 0.0
                    do L = 1, IT
                        ACC_U = ACC_U - HPI_J(L) * FI(J, IT1 - L) &
                                      + GPI_J(L) * DFI(J, IT1 - L)
                    end do
                    UPI(KN, IT) = UPI(KN, IT) + ACC_U
                end do
            else
                ! General variable time-step path: exact convolution over TF(0:NINTER)
                do IT = 1, NINTER
                    ACC_U = 0.0
                    do M = 1, IT
                        TA1 = TF(IT) - TF(M - 1)
                        INV_4K1 = 1.0 / (4.0 * K_DIFF * TA1)
                        G1 = 0.0
                        H1 = 0.0
                        if (M == IT) then
                            do I1 = 1, NG
                                R2 = R2_LOC(I1)
                                A1 = R2 * INV_4K1
                                IU = EXPI(A1) / (4.0 * PI)
                                if (R2 > 1.0e-24 .and. A1 < 200.0) then
                                    IQ = DN_LOC(I1) * exp(-A1) / (2.0 * PI * R2)
                                else
                                    IQ = 0.0
                                end if
                                G1 = G1 + IU * WEFF_LOC(I1)
                                H1 = H1 + IQ * WEFF_LOC(I1)
                            end do
                        else
                            TA2 = TF(IT) - TF(M)
                            INV_4K2 = 1.0 / (4.0 * K_DIFF * TA2)
                            do I1 = 1, NG
                                R2 = R2_LOC(I1)
                                A1 = R2 * INV_4K1
                                A2 = R2 * INV_4K2
                                IU = (EXPI(A1) - EXPI(A2)) / (4.0 * PI)
                                if (R2 > 1.0e-24) then
                                    if (A1 < 200.0) then
                                        E1_EXP = exp(-A1)
                                    else
                                        E1_EXP = 0.0
                                    end if
                                    if (A2 < 200.0) then
                                        E2_EXP = exp(-A2)
                                    else
                                        E2_EXP = 0.0
                                    end if
                                    IQ = DN_LOC(I1) * (E1_EXP - E2_EXP) / (2.0 * PI * R2)
                                else
                                    IQ = 0.0
                                end if
                                G1 = G1 + IU * WEFF_LOC(I1)
                                H1 = H1 + IQ * WEFF_LOC(I1)
                            end do
                        end if
                        ACC_U = ACC_U - H1 * FI(J, M) + G1 * DFI(J, M)
                    end do
                    UPI(KN, IT) = UPI(KN, IT) + ACC_U
                end do
            end if
        end do

        ! Superimpose internal line sources / sinks (QLINE)
        if (NSRC > 0) then
            do IT = 1, NINTER
                UPI(KN, IT) = UPI(KN, IT) + EVAL_LINE_SOURCES(XP, YP, IT)
            end do
        end if
    end subroutine EVAL_INTERNAL_POINT

end module assembly_mod
