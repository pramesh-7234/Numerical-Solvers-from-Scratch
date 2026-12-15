        SUBROUTINE BISECTION(LB,UB,K,TOL,EIGVAL,
     $                      N,DIAG_ARR,OFF_DIAG_ARR)
            IMPLICIT NONE 
            INTEGER N,K,COUNT 
            DOUBLE PRECISION LB,UB,A,B,TOL,Z,EIGVAL 
            DOUBLE PRECISION DIAG_ARR(N),OFF_DIAG_ARR(N-1)

            A = LB
            B = UB
            
C           CONVERGING TO THE KTH EIGENVALUE 
            DO WHILE((B-A).GT.TOL)
                Z = (A+B)/2
                CALL STURM_COUNTING(Z,COUNT,N,DIAG_ARR,OFF_DIAG_ARR)
                IF (COUNT.GE.K) THEN 
                    B = Z 
                ELSE 
                    A = Z 
                ENDIF 
            ENDDO 

            EIGVAL = (A+B)/2

            RETURN 
            END
            
            



