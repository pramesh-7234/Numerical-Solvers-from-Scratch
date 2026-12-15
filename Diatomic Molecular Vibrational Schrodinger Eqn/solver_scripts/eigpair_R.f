        SUBROUTINE EIGENPAIR_RESIDUAL(N, DIAG_ARR, OFF_DIAG_ARR, 
     $      X_ARR, EIGVAL,R)
            IMPLICIT NONE 
            INTEGER I,N
            DOUBLE PRECISION DIAG_ARR(N),OFF_DIAG_ARR(N-1),X_ARR(N)
            DOUBLE PRECISION EIGVAL,R,R_ARR(N),SUM_SQ
            
            R_ARR(1) = (DIAG_ARR(1) - EIGVAL) * X_ARR(1) + 
     $                 (OFF_DIAG_ARR(1) * X_ARR(2))
            
            R_ARR(N) = (DIAG_ARR(N) - EIGVAL) * X_ARR(N) + 
     $                 (OFF_DIAG_ARR(N-1) * X_ARR(N-1))
            
            SUM_SQ = R_ARR(1)**2 + R_ARR(N)**2

            DO I=2,N-1 
                R_ARR(I) = (DIAG_ARR(I) - EIGVAL) * X_ARR(I) + 
     $                     (OFF_DIAG_ARR(I-1) * X_ARR(I-1)) + 
     $                     (OFF_DIAG_ARR(I) * X_ARR(I+1))
                SUM_SQ = SUM_SQ + R_ARR(I)**2
            ENDDO 

            R = SQRT(SUM_SQ)

            RETURN 
            END 