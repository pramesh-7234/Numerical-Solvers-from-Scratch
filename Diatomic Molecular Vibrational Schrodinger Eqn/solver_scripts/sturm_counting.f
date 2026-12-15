        SUBROUTINE STURM_COUNTING(Z,COUNT,N,DIAG_ARR,OFF_DIAG_ARR)
            IMPLICIT NONE 
            INTEGER COUNT,I,N 
            DOUBLE PRECISION Z,DIAG_ARR(N),OFF_DIAG_ARR(N-1),Q
            DOUBLE PRECISION SAFEMIN,PIVMIN,MAX_OFFDIAG_SQ 

C           PIVMIN IS USED TO REPLACE Q IF Q IS TOO SMALL AND MIGHT CAUSE 
C           OVERFLOW DURING DIVISION 
C           VALUE OF SAFEMIN IS TAKEN IN ACCORDANCE TO THE IEEE STANDARD
C           FOR DOUBLE PRECISION

            MAX_OFFDIAG_SQ = 0
            DO I=1,N-1,1
                IF(OFF_DIAG_ARR(I)**2.GT.MAX_OFFDIAG_SQ) THEN 
                    MAX_OFFDIAG_SQ = OFF_DIAG_ARR(I)**2
                ENDIF  
            ENDDO
            SAFEMIN = TINY(1D0)
            PIVMIN = SAFEMIN * DMAX1(1D0,MAX_OFFDIAG_SQ)

            COUNT = 0 

C           FIRST ITERATION
            Q = DIAG_ARR(1) - Z 
            IF (ABS(Q).LT.PIVMIN) THEN 
                Q = -PIVMIN 
            ENDIF 
            IF (Q.LT.0D0) THEN 
                COUNT = COUNT + 1 
            ENDIF 

C           SUBSEQUENT ITERATIONS
            DO I =2,N,1 
                Q = (DIAG_ARR(I) - Z) - (OFF_DIAG_ARR(I-1)**2/Q)

                IF(ABS(Q).LT.PIVMIN) THEN 
                    Q = -PIVMIN
                ENDIF

                IF (Q.LT.0D0) THEN 
                    COUNT = COUNT + 1 
                ENDIF 
            ENDDO 

C           "COUNT" GIVES THE TOTAL NUMBER OF EIGENVALUES LESS THAN Z

            RETURN 
            END 