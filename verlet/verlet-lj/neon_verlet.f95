PROGRAM neon_verlet
    IMPLICIT NONE

    INTEGER, PARAMETER :: wp = SELECTED_REAL_KIND(p=13, r=300)

    REAL(KIND=wp), PARAMETER :: amu_to_me = 1822.888486209_wp
    REAL(KIND=wp), PARAMETER :: bohr_to_angstrom = 0.529177210903_wp

    INTEGER :: nk, n, k, i
    REAL(KIND=wp) :: tau, sigma, epsilon, time
    REAL(KIND=wp) :: ekin, epot, etot

    REAL(KIND=wp), DIMENSION(:), ALLOCATABLE :: mass
    REAL(KIND=wp), DIMENSION(:,:), ALLOCATABLE :: x, v, f, fnext

    OPEN(UNIT=11, FILE='input.dat', STATUS='old', ACTION='read')

    READ(UNIT=11, FMT=*) nk, tau
    READ(UNIT=11, FMT=*) sigma, epsilon
    READ(UNIT=11, FMT=*) n

    ALLOCATE(mass(n), x(n,3), v(n,3), f(n,3), fnext(n,3))

    DO i = 1, n
        READ(UNIT=11, FMT=*) mass(i), x(i,:), v(i,:)
    END DO

    CLOSE(11)

    mass = mass * amu_to_me

    DO i = 1, n
        CALL calculate_force(i, x, sigma, epsilon, f(i,:))
    END DO

    OPEN(UNIT=12, FILE='trajectory.xyz', &
         STATUS='replace', ACTION='write')

    DO k = 1, nk

        DO i = 1, n
            x(i,:) = x(i,:) + v(i,:)*tau + &
                   0.5_wp*f(i,:)*tau**2/mass(i)
        END DO

        DO i = 1, n
            CALL calculate_force(i, x, sigma, epsilon, fnext(i,:))
        END DO

        DO i = 1, n
            v(i,:) = v(i,:) + &
                   0.5_wp*(f(i,:) + fnext(i,:))*tau/mass(i)
        END DO

        f = fnext

        time = k*tau

        WRITE(UNIT=12, FMT=*) n
        WRITE(UNIT=12, FMT=*) time

        DO i = 1, n
            WRITE(UNIT=12, FMT='(A2,3(1X,F20.10))') 'Ne', &
                 x(i,:)*bohr_to_angstrom
        END DO

        IF (MOD(k,100) == 0) THEN

            ekin = 0.0_wp

            DO i = 1, n
                ekin = ekin + 0.5_wp*mass(i)*SUM(v(i,:)**2)
            END DO

            epot = potential_energy(x, sigma, epsilon)
            etot = ekin + epot

            PRINT '(I7,3F13.8)', k, ekin, epot, etot

        END IF

    END DO

    CLOSE(12)

    PRINT '(A,F18.10)', 'Final z of atom 1 (Bohr): ', x(1,3)

    DEALLOCATE(mass, x, v, f, fnext)

CONTAINS

    SUBROUTINE calculate_force(a, pos, sig, eps, force)

        INTEGER, INTENT(IN) :: a
        REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: pos
        REAL(KIND=wp), INTENT(IN) :: sig, eps
        REAL(KIND=wp), DIMENSION(:), INTENT(OUT) :: force

        INTEGER :: b
        REAL(KIND=wp) :: r2, sr6, sr12
        REAL(KIND=wp), DIMENSION(3) :: dr

        force = 0.0_wp

        DO b = 1, SIZE(pos,1)

            IF (b == a) CYCLE

            dr = pos(a,:) - pos(b,:)
            r2 = SUM(dr**2)

            IF (r2 <= 0.0_wp) STOP 'Atoms overlap'

            sr6 = (sig**2/r2)**3
            sr12 = sr6**2

            force = force + &
                  24.0_wp*eps*(2.0_wp*sr12-sr6)*dr/r2

        END DO

    END SUBROUTINE calculate_force


    FUNCTION potential_energy(pos, sig, eps) RESULT(energy)

        REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: pos
        REAL(KIND=wp), INTENT(IN) :: sig, eps

        REAL(KIND=wp) :: energy, r2, sr6
        REAL(KIND=wp), DIMENSION(3) :: dr

        INTEGER :: a, b

        energy = 0.0_wp

        DO a = 1, SIZE(pos,1)
            DO b = 1, a-1

                dr = pos(a,:) - pos(b,:)
                r2 = SUM(dr**2)

                IF (r2 <= 0.0_wp) STOP 'Atoms overlap'

                sr6 = (sig**2/r2)**3

                energy = energy + &
                       4.0_wp*eps*(sr6**2-sr6)

            END DO
        END DO

    END FUNCTION potential_energy

END PROGRAM neon_verlet

