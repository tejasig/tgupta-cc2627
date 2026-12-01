PROGRAM verlet_2
    IMPLICIT NONE

    INTEGER, PARAMETER :: wp = SELECTED_REAL_KIND(p=13, r=300)
    ! p=13 means at least 13 significant decimal digits and r=300 means exponent range from 10^-300 to 10^300
    INTEGER :: nk, n, i, k

    REAL(KIND=wp) :: tau, time ! Time step

    REAL(KIND=wp), PARAMETER :: fx = 0.0_wp 
    REAL(KIND=wp), PARAMETER :: fy = 0.1_wp
    REAL(KIND=wp), PARAMETER :: fz = 0.0_wp

    REAL(KIND=wp), DIMENSION(:), ALLOCATABLE :: mass
    REAL(KIND=wp), DIMENSION(:,:), ALLOCATABLE :: x, v, f, fnext

    OPEN(UNIT=11, FILE="input.dat", STATUS="old", ACTION="read")

    READ(UNIT=11, FMT=*) nk, tau
    READ(UNIT=11, FMT=*) n

    ALLOCATE(mass(n))
    ALLOCATE(x(n,3), v(n,3), f(n,3), fnext(n,3))

    DO i = 1, n
        READ(UNIT=11, FMT=*) mass(i), x(i,:), v(i,:)
    END DO

    CLOSE(11)

    DO i = 1, n
        f(i,:) = (/ fx, fy, fz /)
    END DO

    OPEN(UNIT=12, FILE="trajectory.dat", &
         STATUS="replace", ACTION="write")

    DO k = 1, nk

        ! Positions
        DO i = 1, n
            x(i,:) = x(i,:) + v(i,:)*tau &
                   + (f(i,:)/(2.0_wp*mass(i)))*tau**2
        END DO

        ! Constant force
        fnext = f

        ! Velocities
        DO i = 1, n
            v(i,:) = v(i,:) &
                   + ((f(i,:) + fnext(i,:))/(2.0_wp*mass(i)))*tau
        END DO

        
        f = fnext ! Fortran reads from left to right unlike Python which reads from right to left.

        
        time = k*tau

        
        DO i = 1, n
            WRITE(UNIT=12, FMT=*) k, time, i, x(i,:)
        END DO

    END DO

    CLOSE(12)

    ! Deallocation
    DEALLOCATE(mass, x, v, f, fnext)

END PROGRAM verlet_2

