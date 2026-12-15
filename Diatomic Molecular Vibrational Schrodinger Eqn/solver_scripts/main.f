        PROGRAM MAIN 
        IMPLICIT NONE 
        INTEGER N,I,J,NUM_STATES,ITER,ISTATE
        DOUBLE PRECISION RMIN,RMAX,H,LAM
        DOUBLE PRECISION RARRAY(10000),MORSE_ARRAY(10000),
     $                   HARMONIC_ARRAY(10000)
        DOUBLE PRECISION DIAG_ARR_HARMONIC(10000),DIAG_ARR_MORSE(10000)
        DOUBLE PRECISION OFF_DIAGONAL_ARR(10000)
        DOUBLE PRECISION LB,UB,BISTOL,EIGVAL,INVITERTOL,SQ_INTEGRAL
        DOUBLE PRECISION R_HISTORY(1000)
        DOUBLE PRECISION EIGVECS_HARMONIC(10000,6)
        DOUBLE PRECISION EIGVECS_MORSE(10000,6)
        DOUBLE PRECISION OVERLAP_MATRIX_HARMONIC(10000,6)
        DOUBLE PRECISION OVERLAP_MATRIX_MORSE(10000,6)
C-------------------------------------------------------------------------------
C       GRID GENERATION 
C-------------------------------------------------------------------------------

        READ (*,*) N,RMIN,RMAX,LAM,NUM_STATES,BISTOL,INVITERTOL 

C       SPACING BETWEEN TWO POINTS IN THE DISCRETIZED DOMAIN
        H = (RMAX - RMIN)/(DBLE(N) + 1D0)

        CALL LINSPACE(N,RMIN,RMAX,H,RARRAY)
        CALL POTN_DATA_GEN(N,RARRAY,HARMONIC_ARRAY,MORSE_ARRAY)

C ------------------------------------------------------------------------------
C       POTENTIAL ARRAY GENERATION
C-------------------------------------------------------------------------------

C       WRITING THE RARRAY,HARMONIC AND MORSE POTENTIALS 
C       TO FILE "1d_grid.dat","potential_data.dat"

        OPEN(UNIT=10,FILE="results/1d_grid.dat",STATUS="UNKNOWN")
        OPEN(UNIT=20,FILE="results/potential_data.dat",STATUS="UNKNOWN")
        DO I=1,N+2
                WRITE(10,*) RARRAY(I) 
                WRITE(20,*) HARMONIC_ARRAY(I),MORSE_ARRAY(I)
        ENDDO 
        CLOSE(10)
        CLOSE(20)
        
C-------------------------------------------------------------------------------
C       DISCRETIZING THE SCHRODINGER EQUATION TO CONSTRUCT THE HAMILTONIAN
C-------------------------------------------------------------------------------

        CALL HAMILTONIAN(N,LAM,H,HARMONIC_ARRAY,MORSE_ARRAY,
     $                   DIAG_ARR_HARMONIC,DIAG_ARR_MORSE,
     $                   OFF_DIAGONAL_ARR)

C       WRITING HAMILTONIAN DIAGONAL AND OFF-DIAGONAL TO FILE "hamiltonian.dat"
        OPEN(UNIT=30,FILE="results/hamiltonian.dat",STATUS="UNKNOWN")
        DO I=1,N-1
            WRITE(30,*) DIAG_ARR_HARMONIC(I),
     $                  DIAG_ARR_MORSE(I),OFF_DIAGONAL_ARR(I)
        ENDDO

        WRITE(30,*) DIAG_ARR_HARMONIC(N),DIAG_ARR_MORSE(N)
        CLOSE(30)

C-------------------------------------------------------------------------------
C       CALCULATING AND STORING EIGENVALUES
C-------------------------------------------------------------------------------

C       WRITING EIGENVALUES TO FILE "eigenvalues_xxx.dat"
C       EIGENVALUES OF HARMONIC OSCILLATOR 

        OPEN(UNIT=40,FILE="results/eigenvalues_harmonic.dat",
     $  STATUS="UNKNOWN")
        CALL GERSHGORIN_BOUNDS(N, DIAG_ARR_HARMONIC, 
     $                         OFF_DIAGONAL_ARR,LB,UB)
        WRITE(40,*) "#      STATE       EIGENVALUE"

        DO I = 1,NUM_STATES

                CALL BISECTION(LB,UB,I,BISTOL,EIGVAL,N,
     $          DIAG_ARR_HARMONIC,OFF_DIAGONAL_ARR)    
                
                WRITE(40,*) I,EIGVAL
        ENDDO 
        CLOSE(40)

C       EIGENVALUES OF MORSE OSCILLATOR 

        OPEN(UNIT=50,FILE="results/eigenvalues_morse.dat",
     $  STATUS="UNKNOWN")
        CALL GERSHGORIN_BOUNDS(N, DIAG_ARR_MORSE, 
     $                        OFF_DIAGONAL_ARR,LB,UB)
        WRITE(50,*) "#        STATE       EIGENVALUE"

        DO I = 1,NUM_STATES
                CALL BISECTION(LB,UB,I,BISTOL,EIGVAL,N,
     $          DIAG_ARR_MORSE,OFF_DIAGONAL_ARR)    
                
                WRITE(50,*) I,EIGVAL
        ENDDO 
        CLOSE(50)  

C-----------------------------------------------------------------------
C       CALCULATING, NORMALIZING AND SAVING EIGENVECTORS
C-----------------------------------------------------------------------

        OPEN(UNIT=60,FILE="results/eigenvectors_harmonic.dat",
     $  STATUS="UNKNOWN")
        OPEN(UNIT=70,FILE="results/eigenvectors_morse.dat",
     $  STATUS="UNKNOWN")
        OPEN(UNIT=80,FILE="results/r_history_harmonic.dat",
     $  STATUS="UNKNOWN")
        OPEN(UNIT=90,FILE="results/r_history_morse.dat",
     $  STATUS="UNKNOWN")

C       READING EIGENVALUES FOR EIGENVECTOR GENERATION

        OPEN(UNIT=40,FILE="results/eigenvalues_harmonic.dat",
     $  STATUS="OLD")
        OPEN(UNIT=50,FILE="results/eigenvalues_morse.dat",
     $  STATUS="OLD")

C       SKIPPING FILE HEADERS
        READ(40,*)
        READ(50,*)

        DO I=1,NUM_STATES

C       HARMONIC OSCILLATOR EIGENVECTORS

            READ(40,*) ISTATE,EIGVAL

            CALL INVERSE_SHIFTED_ITER(N,DIAG_ARR_HARMONIC,
     $          OFF_DIAGONAL_ARR,EIGVAL,EIGVECS_HARMONIC(1,I),
     $          INVITERTOL,R_HISTORY,ITER)

C       PHYSICAL NORMALIZATION

            CALL TRAPEZOIDAL_INT(N,H,EIGVECS_HARMONIC(1,I),
     $          SQ_INTEGRAL)

            DO J=1,N
                EIGVECS_HARMONIC(J,I) =
     $              EIGVECS_HARMONIC(J,I)/SQRT(SQ_INTEGRAL)
            ENDDO

C       WRITING EIGENVECTORS TO FILE

            DO J=1,N
                WRITE(60,*) I,J,EIGVECS_HARMONIC(J,I)
            ENDDO

C       WRITING EIGENPAIR RESIDUAL HISTORY TO FILE

            DO J=1,ITER
                WRITE(80,*) I,J,R_HISTORY(J)
            ENDDO

C       MORSE OSCILLATOR EIGENVECTORS

            READ(50,*) ISTATE,EIGVAL

            CALL INVERSE_SHIFTED_ITER(N,DIAG_ARR_MORSE,
     $          OFF_DIAGONAL_ARR,EIGVAL,EIGVECS_MORSE(1,I),
     $          INVITERTOL,R_HISTORY,ITER)

C       PHYSICAL NORMALIZATION

            CALL TRAPEZOIDAL_INT(N,H,EIGVECS_MORSE(1,I),
     $          SQ_INTEGRAL)

            DO J=1,N
                EIGVECS_MORSE(J,I) =
     $              EIGVECS_MORSE(J,I)/SQRT(SQ_INTEGRAL)
            ENDDO

C       WRITING EIGENVECTORS TO FILE

            DO J=1,N
                WRITE(70,*) I,J,EIGVECS_MORSE(J,I)
            ENDDO

C       WRITING EIGENPAIR RESIDUAL HISTORY TO FILE

            DO J=1,ITER
                WRITE(90,*) I,J,R_HISTORY(J)
            ENDDO

        ENDDO

        CLOSE(40)
        CLOSE(50)
        CLOSE(60)
        CLOSE(70)
        CLOSE(80)
        CLOSE(90)

C-------------------------------------------------------------------------------
C       VERIFYING ORTHOGONALITY OF WAVEFUNCTIONS 
C-------------------------------------------------------------------------------

        DO I=1,NUM_STATES
            DO J=I,NUM_STATES

                CALL ORTHOGONALITY_CHECK(N,H,
     $          EIGVECS_HARMONIC(1,I),
     $          EIGVECS_HARMONIC(1,J),
     $          OVERLAP_MATRIX_HARMONIC(I,J))

                OVERLAP_MATRIX_HARMONIC(J,I) = 
     $           OVERLAP_MATRIX_HARMONIC(I,J)

                CALL ORTHOGONALITY_CHECK(N,H,
     $          EIGVECS_MORSE(1,I),
     $          EIGVECS_MORSE(1,J),
     $          OVERLAP_MATRIX_MORSE(I,J))

                OVERLAP_MATRIX_MORSE(J,I) = 
     $          OVERLAP_MATRIX_MORSE(I,J)

            ENDDO
        ENDDO

        OPEN(UNIT=100,FILE="results/overlap_harmonic.dat",
     $       STATUS="REPLACE")

        OPEN(UNIT=110,FILE="results/overlap_morse.dat",
     $       STATUS="REPLACE")

        DO I=1,NUM_STATES

            WRITE(100,*) (OVERLAP_MATRIX_HARMONIC(I,J),J=1,NUM_STATES)

            WRITE(110,*) (OVERLAP_MATRIX_MORSE(I,J),J=1,NUM_STATES)

        ENDDO

        CLOSE(100)
        CLOSE(110)
C-------------------------------------------------------------------------------


        STOP
        END 

