!-----------------------------------------------------------------------
! MODULE: data_mod
!> @brief Global variables, physical conversion helpers, and dynamic
!>        memory allocation for the extended 2D Transient BEM solver
!>        (DCC_MODERN + FLOW2DB physical/numerical extensions).
!-----------------------------------------------------------------------
module data_mod
    implicit none

    ! Mathematical constant
    real, parameter :: PI = 3.14159265358979323846

    ! Problem dimensions, physics mode, and file unit numbers
    ! PHYS_MODE: 0 = Potential / Heat diffusion (u, q = du/dn)
    !            1 = Slightly compressible reservoir flow (FLOW2DB: drho <-> p)
    integer :: NE, NN, NINTER, NPI, NG, PHYS_MODE, NSRC
    integer :: INP, IPR, IP1, IP2, IP3, IP4, IP5, IP6, IP7

    ! Physical and temporal parameters
    real :: K_DIFF, DELTA_T
    real :: PERM, PORO, THICK, COMP, VISC, DENS_S, P_S, P_INI, C1_UNIT
    real :: AKVISC, DEN_INI

    ! Solver execution path flags and diagnostics
    logical :: IS_UNIFORM_DT, IS_CONST_KODE, USE_LAG_CACHE
    integer :: N_LU_FACTORS, N_GH_ASSEMBLIES

    ! Dynamically allocated geometry, connectivity, time grid, and BCs
    real,    allocatable :: XG(:), YG(:)
    integer, allocatable :: CONEC(:,:)
    real,    allocatable :: XM(:), YM(:), EL_LEN(:), NX_VEC(:), NY_VEC(:)
    integer, allocatable :: KODE(:,:)
    real,    allocatable :: FI(:,:), DFI(:,:)
    real,    allocatable :: TF(:), DT(:)

    ! Line sources / sinks (QLINE)
    real,    allocatable :: XSRC(:), YSRC(:)
    real,    allocatable :: QSRC(:,:), SRC_EFF(:,:)

    ! Dynamically allocated BEM influence and system matrices
    ! Fast path (USE_LAG_CACHE=.true.): G(NE,NE,NINTER), H(NE,NE,NINTER)
    ! Variable dt (USE_LAG_CACHE=.false.): G_CURR(NE,NE), H_CURR(NE,NE) [O(NE^2)]
    real,    allocatable :: G(:,:,:), H(:,:,:)
    real,    allocatable :: G_CURR(:,:), H_CURR(:,:)
    real,    allocatable :: A_MAT(:,:), B_MAT(:,:), C_MAT(:,:)
    real,    allocatable :: RHS(:), VPR(:)
    integer, allocatable :: IPIV(:)

    ! Dynamically allocated internal point coordinates and results
    real,    allocatable :: XI(:), YI(:)
    real,    allocatable :: UPI(:,:)

contains

    !-------------------------------------------------------------------
    !> @brief Converts reservoir pressure p to density variation drho = rho - rho_ini.
    !-------------------------------------------------------------------
    pure real function PRESSURE_TO_DDEN(P_VAL)
        implicit none
        real, intent(in) :: P_VAL
        PRESSURE_TO_DDEN = DENS_S * exp(COMP * (P_VAL - P_S)) - DEN_INI
    end function PRESSURE_TO_DDEN

    !-------------------------------------------------------------------
    !> @brief Converts density variation drho = rho - rho_ini back to pressure p.
    !-------------------------------------------------------------------
    pure real function DDEN_TO_PRESSURE(DDEN_VAL)
        implicit none
        real, intent(in) :: DDEN_VAL
        real :: DEN_TOT
        DEN_TOT = max(DDEN_VAL + DEN_INI, 1.0e-30)
        DDEN_TO_PRESSURE = P_S + log(DEN_TOT / DENS_S) / COMP
    end function DDEN_TO_PRESSURE

    !-------------------------------------------------------------------
    !> @brief Allocates core dynamic arrays based on NE, NN, NINTER, NPI, NSRC.
    !-------------------------------------------------------------------
    subroutine allocate_arrays()
        implicit none
        integer :: NSRC_ALLOC, NPI_ALLOC

        allocate(XG(NN), YG(NN))
        allocate(CONEC(NE, 2))
        allocate(XM(NE), YM(NE), EL_LEN(NE), NX_VEC(NE), NY_VEC(NE))
        allocate(KODE(NE, NINTER))
        allocate(FI(NE, NINTER), DFI(NE, NINTER))
        allocate(TF(0:NINTER), DT(NINTER))

        NSRC_ALLOC = max(1, NSRC)
        allocate(XSRC(NSRC_ALLOC), YSRC(NSRC_ALLOC))
        allocate(QSRC(NSRC_ALLOC, NINTER), SRC_EFF(NSRC_ALLOC, NINTER))

        allocate(A_MAT(NE, NE), B_MAT(NE, NE), C_MAT(NE, NE))
        allocate(RHS(NE), VPR(NE))
        allocate(IPIV(NE))

        NPI_ALLOC = max(1, NPI)
        allocate(XI(NPI_ALLOC), YI(NPI_ALLOC))
        allocate(UPI(NPI_ALLOC, NINTER))

        XG      = 0.0
        YG      = 0.0
        CONEC   = 0
        XM      = 0.0
        YM      = 0.0
        EL_LEN  = 0.0
        NX_VEC  = 0.0
        NY_VEC  = 0.0
        KODE    = 0
        FI      = 0.0
        DFI     = 0.0
        TF      = 0.0
        DT      = 0.0
        XSRC    = 0.0
        YSRC    = 0.0
        QSRC    = 0.0
        SRC_EFF = 0.0
        A_MAT   = 0.0
        B_MAT   = 0.0
        C_MAT   = 0.0
        RHS     = 0.0
        VPR     = 0.0
        IPIV    = 0
        XI      = 0.0
        YI      = 0.0
        UPI     = 0.0

        N_LU_FACTORS    = 0
        N_GH_ASSEMBLIES = 0
    end subroutine allocate_arrays

    !-------------------------------------------------------------------
    !> @brief Allocates influence matrices according to detected execution path:
    !>        - Fast path (uniform dt within memory cap): G, H (NE, NE, NINTER)
    !>        - General path (variable dt): G_CURR, H_CURR (NE, NE) -> O(NE^2)
    !-------------------------------------------------------------------
    subroutine allocate_influence_matrices()
        implicit none

        if (USE_LAG_CACHE) then
            allocate(G(NE, NE, NINTER), H(NE, NE, NINTER))
            G = 0.0
            H = 0.0
        else
            allocate(G_CURR(NE, NE), H_CURR(NE, NE))
            G_CURR = 0.0
            H_CURR = 0.0
        end if
    end subroutine allocate_influence_matrices

    !-------------------------------------------------------------------
    !> @brief Deallocates all dynamic arrays.
    !-------------------------------------------------------------------
    subroutine deallocate_arrays()
        implicit none

        if (allocated(XG))      deallocate(XG)
        if (allocated(YG))      deallocate(YG)
        if (allocated(CONEC))   deallocate(CONEC)
        if (allocated(XM))      deallocate(XM)
        if (allocated(YM))      deallocate(YM)
        if (allocated(EL_LEN))  deallocate(EL_LEN)
        if (allocated(NX_VEC))  deallocate(NX_VEC)
        if (allocated(NY_VEC))  deallocate(NY_VEC)
        if (allocated(KODE))    deallocate(KODE)
        if (allocated(FI))      deallocate(FI)
        if (allocated(DFI))     deallocate(DFI)
        if (allocated(TF))      deallocate(TF)
        if (allocated(DT))      deallocate(DT)
        if (allocated(XSRC))    deallocate(XSRC)
        if (allocated(YSRC))    deallocate(YSRC)
        if (allocated(QSRC))    deallocate(QSRC)
        if (allocated(SRC_EFF)) deallocate(SRC_EFF)
        if (allocated(G))       deallocate(G)
        if (allocated(H))       deallocate(H)
        if (allocated(G_CURR))  deallocate(G_CURR)
        if (allocated(H_CURR))  deallocate(H_CURR)
        if (allocated(A_MAT))   deallocate(A_MAT)
        if (allocated(B_MAT))   deallocate(B_MAT)
        if (allocated(C_MAT))   deallocate(C_MAT)
        if (allocated(RHS))     deallocate(RHS)
        if (allocated(VPR))     deallocate(VPR)
        if (allocated(IPIV))    deallocate(IPIV)
        if (allocated(XI))      deallocate(XI)
        if (allocated(YI))      deallocate(YI)
        if (allocated(UPI))     deallocate(UPI)
    end subroutine deallocate_arrays

end module data_mod
