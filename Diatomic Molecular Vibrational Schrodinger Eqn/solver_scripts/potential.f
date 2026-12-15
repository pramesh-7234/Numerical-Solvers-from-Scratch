        SUBROUTINE POTN_DATA_GEN(N,RARRAY,HARMONIC_ARRAY,MORSE_ARRAY)
            IMPLICIT NONE 
            INTEGER N,I 
            DOUBLE PRECISION RARRAY(N+2), MORSE_ARRAY(N+2)
            DOUBLE PRECISION HARMONIC_ARRAY(N+2)

            DO I=1,N+2,1
                HARMONIC_ARRAY(I) = RARRAY(I)**2
                MORSE_ARRAY(I) = (1D0 - EXP(-RARRAY(I)))**2 
            ENDDO 

            RETURN 
            END 