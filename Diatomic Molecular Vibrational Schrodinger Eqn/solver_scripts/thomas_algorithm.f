        SUBROUTINE THOMAS_ALGORITHM(N, DIAG_ARR_ARG, OFF_DIAG_ARR, 
     $      RHS_ARR_ARG,SOLN_ARR,INFO)
            USE, INTRINSIC :: IEEE_ARITHMETIC
            IMPLICIT NONE 
            INTEGER I,N,INFO 
            DOUBLE PRECISION DIAG_ARR_ARG(N), RHS_ARR_ARG(N)
            DOUBLE PRECISION RHS_ARR(N),SOLN_ARR(N)
            DOUBLE PRECISION DIAG_ARR(N),OFF_DIAG_ARR(N-1)
            DOUBLE PRECISION SCALE,PIVTOL,VAL

C-------------------------------------------------------------------------
C           CREATING LOCAL ARRAYS FOR HAMILTONIAN ARRAYS
C           DONE TO PREVENT CHANING ORIGINAL HAMILTONIAN ARRAYS
C           THIS IS DONE SINCE FORTRAN PASSES VALUES BY REFERENCE
            DO I=1,N
                DIAG_ARR(I) = DIAG_ARR_ARG(I)
                RHS_ARR(I) = RHS_ARR_ARG(I)
            ENDDO 
C-------------------------------------------------------------------------
C           CHECKING FOR FINITENESS OF INPUT ARRAYS
            DO I=1,N
                VAL = DIAG_ARR(I)
                IF(.NOT.IEEE_IS_FINITE(VAL)) THEN 
C               IF INPUT DIAGONAL ARRAY IS NOT FINITE 
                    INFO = -3
                    RETURN 
                ENDIF  
            ENDDO 

            DO I=1,N 
                VAL = RHS_ARR(I)
                IF(.NOT.IEEE_IS_FINITE(VAL)) THEN 
C               IF INPUT RHS ARRAY IS NOT FINITE 
                    INFO = -3
                    RETURN 
                ENDIF 
            ENDDO

            DO I=1,N-1 
                VAL = OFF_DIAG_ARR(I)
                IF(.NOT.IEEE_IS_FINITE(VAL)) THEN 
C               IF INPUT RHS ARRAY IS NOT FINITE 
                    INFO = -3
                    RETURN 
                ENDIF 
            ENDDO
C------------------------------------------------------------------------
C           SCALING OF PIVOT TOLERANCE VALUES AND ERROR INDEX 

            SCALE = DMAX1(1D0 , MAXVAL(ABS(DIAG_ARR_ARG)) , 
     $      MAXVAL(ABS(OFF_DIAG_ARR)))
            PIVTOL = 10D0 * EPSILON(1D0) * SCALE 
C           PIVTOL TO CHECK FOR DANGEROUSLY SMALL PIVOT VALUES
            INFO=0
C           INFO VAR FOR STORING ERROR REASON

C           0      : SUCCESFUL EXECUTION ; NO ISSUES 
C           1 TO N : VERY SMALL PIVOT / ZERO PIVOT AT NTH PIVOT 
C           -2     : NaN OR Infinite RESULT 
C           -3     : NON FINITE INPUT DATA 

C---------------------------------------------------------------------------

C           PERFORMING FORWARD SUBSTITUTION
C           THE FIRST DIAGONAL ELEMENT STAYS AS IT IS
            DO I = 2,N 
C           UPDATING DIAGONAL ELEMENTS AND RHS ELEMENTS
                IF(ABS(DIAG_ARR(I-1)).LT.PIVTOL) THEN 
                    WRITE(*,*) "PIVOT IS TOO SMALL, DIVISION OVERFLOW"
                    WRITE(*,*) "ITERATION: ",I 
                    INFO = I-1
                    RETURN 
                ENDIF 
                DIAG_ARR(I) = DIAG_ARR(I) - 
     $          (OFF_DIAG_ARR(I-1)**2/DIAG_ARR(I-1)) 

                RHS_ARR(I) = RHS_ARR(I) - 
     $          (OFF_DIAG_ARR(I-1)/DIAG_ARR(I-1)) * RHS_ARR(I-1)
            ENDDO

            IF(ABS(DIAG_ARR(N)).LT.PIVTOL) THEN
                INFO = N
                RETURN
            ENDIF  
             
            DO I=1,N 
                VAL = DIAG_ARR(I)
                IF (.NOT.IEEE_IS_FINITE(VAL)) THEN
C           IF TRANSFORMED DIAGONAL IS NOT FINITE 
                    INFO = -2
                    RETURN
                ENDIF
            ENDDO

            DO I=1,N 
                VAL = RHS_ARR(I)
                IF (.NOT.IEEE_IS_FINITE(VAL)) THEN
C           IF TRANSFORMED DIAGONAL IS NOT FINITE 
                    INFO = -2
                    RETURN
                ENDIF
            ENDDO

C--------------------------------------------------------------------------

C           BACKWARD SUBSTITUTION 
            SOLN_ARR(N) = RHS_ARR(N)/DIAG_ARR(N)
            DO I = N-1,1,-1
                SOLN_ARR(I)=(RHS_ARR(I)-SOLN_ARR(I+1)*OFF_DIAG_ARR(I))/ 
     $          DIAG_ARR(I)
            ENDDO 

            DO I=1,N
                VAL = SOLN_ARR(I)
                IF (.NOT.IEEE_IS_FINITE(VAL)) THEN
C               IF COMPUTED SOLN ARRAY IS NOT FINITE 
                    INFO = -2
                    RETURN
                ENDIF
            ENDDO

            RETURN 
            END 