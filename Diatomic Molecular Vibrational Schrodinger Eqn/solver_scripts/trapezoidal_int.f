        SUBROUTINE TRAPEZOIDAL_INT(N,H,Y_ARR,INTEGRAL)
            IMPLICIT NONE 
            INTEGER I,N
            DOUBLE PRECISION H,Y_ARR(N),INTEGRAL,SUM_SQ 

            SUM_SQ = 0D0
            DO I=1,N 
                SUM_SQ = SUM_SQ + Y_ARR(I)**2
            ENDDO 
            INTEGRAL = H * SUM_SQ 

            RETURN 
            END 