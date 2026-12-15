        SUBROUTINE ORTHOGONALITY_CHECK(N,H,Y_ARR1,Y_ARR2,INNER_PROD)
            IMPLICIT NONE 
            INTEGER I,N
            DOUBLE PRECISION H,Y_ARR1(N),Y_ARR2(N)
            DOUBLE PRECISION SUM_DOTPROD,INNER_PROD 

            SUM_DOTPROD = 0D0 

            DO I=1,N 
                SUM_DOTPROD = SUM_DOTPROD + Y_ARR1(I)*Y_ARR2(I)
            ENDDO 
            INNER_PROD = H * SUM_DOTPROD 

            RETURN 
            END 


