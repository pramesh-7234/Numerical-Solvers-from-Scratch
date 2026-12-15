        SUBROUTINE INVERSE_SHIFTED_ITER(N,DIAG_ARR,OFF_DIAG_ARR,
     $      EIGVAL,EIGVEC,TOL,R_HISTORY,ITER)
            USE, INTRINSIC :: IEEE_ARITHMETIC 
            IMPLICIT NONE 
            INTEGER I,N,INFO,ITER,MAXITER 
            DOUBLE PRECISION DIAG_ARR(N),OFF_DIAG_ARR(N-1)
            DOUBLE PRECISION DIAG_ARR_SHIFTED(N)
            DOUBLE PRECISION SHIFT,DELTA,EIGVAL,TOL,SUM_SQ,R 
            DOUBLE PRECISION EIGVEC(N),X(N) 
            DOUBLE PRECISION R_HISTORY(1000)


C--------------------------------------------------------------------
C           TASK 1: SOLVING THE LINEAR SYSTEM OF EQUATIONS FOR THE 
C                   SHIFTED HAMILTONIAN 

            ITER = 0
            MAXITER = 1000
            R = HUGE(1D0)
            DELTA = 1D-6 
            SHIFT = EIGVAL + DELTA 
            DO I=1,N 
                DIAG_ARR_SHIFTED(I) = DIAG_ARR(I) - SHIFT 
            ENDDO 
            
C           GENERATING GUESS VECTOR X (THIS IS THE STARTING POINT)
C           USING INBUILT SUBROUTINE FOR GENERATING RANDOM NUMBER 
            DO I=1,N 
                CALL RANDOM_NUMBER(X(I))
C               CENTERING AROUND 0 WITH INTERVAL AS [-1,1]                
                X(I) = 2D0*X(I) - 1D0
            ENDDO 

C           NORMALISING RANDOM GENERATED VECTOR 
            SUM_SQ = 0D0 
            DO I=1,N
                SUM_SQ = SUM_SQ + X(I)**2
            ENDDO  
            IF(.NOT.IEEE_IS_FINITE(SUM_SQ).OR.SUM_SQ.LE.0D0) THEN 
                WRITE(*,*) "SQUARED SUM OF RANDOM VEC IS NOT FINITE"
                WRITE(*,*) "OR IS LE 0" 
                STOP 1
            ENDIF  
            DO I=1,N 
                X(I) = X(I)/SQRT(SUM_SQ)
            ENDDO 

C           FILLING R_HISTORY ARRAY WITH NAN VALUES IN CASE THE LOOP STOPS BEFORE MAXITER
            DO I=1,MAXITER
                    R_HISTORY(I) = IEEE_VALUE(0D0,IEEE_QUIET_NAN)
            ENDDO

            DO WHILE(R.GT.TOL)

                IF(ITER.GE.MAXITER) THEN 
                    WRITE(*,*) "CONVERGENCE FAILED FOR EIGVAL", EIGVAL
                    STOP 1
                ENDIF 


C               SOLVING SYSTEM OF EQUATIONS FOR SHIFTED HAMILTONIAN 
                CALL THOMAS_ALGORITHM(N, DIAG_ARR_SHIFTED, OFF_DIAG_ARR, 
     $          X, EIGVEC, INFO)
    
C               TERMINATING PROGRAM IF ERROR ENCOUNTERED 
                IF(INFO.NE.0) THEN 
                    WRITE(*,*) "ERROR ENCOUNTERED"
                    WRITE(*,*) "ERROR CODE: ", INFO 
                    WRITE(*,*) "TERMINATING SIM"
                    STOP 1
                ENDIF 

C               NORMALIZING EIGENVECTOR / SOLN ARRAY 
                SUM_SQ = 0D0 
                DO I=1,N
                    SUM_SQ = SUM_SQ + EIGVEC(I)**2
                ENDDO   

                IF(.NOT.IEEE_IS_FINITE(SUM_SQ).OR.SUM_SQ.LE.0D0) THEN 
                    WRITE(*,*) "SQUARED SUM OF EIGVEC IS NOT FINITE"
                    WRITE(*,*) "OR IS LE 0"
                    WRITE(*,*) "FOR EIGVAL: ", EIGVAL 
                    WRITE(*,*) "ITER: ", ITER 
                    STOP 1
                ENDIF 

                DO I=1,N 
                    EIGVEC(I) = EIGVEC(I)/SQRT(SUM_SQ)
                ENDDO

C               COPYING SOLN ARR TO RHS ARR FOR NEXT ITER                 
                DO I=1,N 
                    X(I) = EIGVEC(I)
                ENDDO 

C               CALCULATING EIGENPAIR RESIDUAL
                CALL EIGENPAIR_RESIDUAL(N,DIAG_ARR,OFF_DIAG_ARR,
     $          EIGVEC,EIGVAL,R)

                IF(.NOT.IEEE_IS_FINITE(R)) THEN
                    WRITE(*,*) "NON FINITE EIGENPAIR RESIDUAL"
                    WRITE(*,*) "FOR EIGVAL: ", EIGVAL
                    STOP 1
                ENDIF
                
                ITER = ITER + 1
                R_HISTORY(ITER) = R

            ENDDO 

            RETURN 
            END 