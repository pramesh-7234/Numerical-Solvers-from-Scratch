        SUBROUTINE GERSHGORIN_BOUNDS(N,DIAG_ARR,OFF_DIAG_ARR,LB,UB)
            IMPLICIT NONE
            INTEGER I,N
            DOUBLE PRECISION LB,UB,R
            DOUBLE PRECISION DIAG_ARR(N),OFF_DIAG_ARR(N-1) 
            LB=HUGE(1D0)
            UB=-HUGE(1D0)

            DO I = 1,N
C               EVALUATING RADIUS FOR ITH DIAGONAL ELEMENT
                IF (N.EQ.1) THEN
                    R = 0D0
                ELSEIF (I.EQ.1) THEN
                    R = ABS(OFF_DIAG_ARR(I))
                ELSEIF (I.EQ.N) THEN
                    R = ABS(OFF_DIAG_ARR(I-1))
                ELSE
                    R = ABS(OFF_DIAG_ARR(I-1)) + ABS(OFF_DIAG_ARR(I))             
                ENDIF

C               UPDATING LOWER BOUND 
                IF ((DIAG_ARR(I)-R).LT.LB) THEN 
                    LB = DIAG_ARR(I) - R 
                ENDIF 

C               UPDATING UPPER BOUND 
                IF ((DIAG_ARR(I)+R).GT.UB) THEN 
                    UB = DIAG_ARR(I) + R 
                ENDIF 

            ENDDO 

            
            RETURN 
            END 