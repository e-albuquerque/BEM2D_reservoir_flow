!-----------------------------------------------------------------------
! PROGRAM: DCC_MODERN (Extended 2D Transient BEM — Heat & FLOW2DB)
!> @brief Solves 2D transient diffusion and slightly compressible porous
!>        media flow using constant boundary elements in space and time,
!>        variable time stepping with uniform fast-path detection,
!>        dynamic BC switching, internal line sources/sinks (QLINE),
!>        OpenMP parallelization, dynamic allocation, and LAPACK.
!-----------------------------------------------------------------------
program DCC_MODERN
    use omp_lib
    use data_mod
    use io_mod
    use assembly_mod
    use solver_mod
    implicit none

    character(len=64) :: FILEIN, FILEOUT
    real :: T_START, T_END, ELAPSED
    integer :: NTHREADS

    ! Unit numbers
    INP = 10
    IPR = 11
    IP1 = 12
    IP2 = 13
    IP3 = 14
    IP4 = 15
    IP5 = 16
    IP6 = 17
    IP7 = 18

    FILEIN  = 'dcc_modern.dat'
    FILEOUT = 'dcc_modern.out'

    open(INP, file=trim(FILEIN),  status='OLD',     action='READ')
    open(IPR, file=trim(FILEOUT), status='REPLACE', action='WRITE')
    open(IP1, file='ubou.dat',    status='REPLACE', action='WRITE')
    open(IP2, file='pbou.dat',    status='REPLACE', action='WRITE')
    open(IP3, file='uint.dat',    status='REPLACE', action='WRITE')

    T_START  = omp_get_wtime()
    NTHREADS = omp_get_max_threads()

    ! 1. Read input data, detect fast path, and allocate dynamic arrays
    call INPUT_DIFF()

    ! 2. Precompute element midpoints, lengths, and outward unit normals
    call PRECOMPUTE_GEOMETRY()

    ! 3. Assemble lag-cached G/H matrices (uniform fast path only)
    if (USE_LAG_CACHE) then
        call MATGH()
    end if

    ! 4. March in time (uniform fast path or general variable-dt on-the-fly O(NE^2))
    call SOLVE_TRANSIENT()

    ! 5. Evaluate solution at internal points in parallel via OpenMP
    call PTINT()

    T_END   = omp_get_wtime()
    ELAPSED = T_END - T_START

    ! 6. Export formatted report and data tables for Python postprocessing
    call OUTPT_DIFF(ELAPSED, NTHREADS)

    write(*, '(A)') trim(JOB_TITLE)
    write(*, '(A, I0, A, I0, A, I0, A, F8.4, A)') &
        'Completed (PHYS_MODE=', PHYS_MODE, ', LU_factors=', N_LU_FACTORS, &
        ', threads=', NTHREADS, ') in ', ELAPSED, ' s.'

    ! 7. Release dynamic memory and close files
    call deallocate_arrays()

    close(INP)
    close(IPR)
    close(IP1)
    close(IP2)
    close(IP3)

end program DCC_MODERN
