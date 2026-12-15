      SUBROUTINE LINSPACE(N,RMIN,RMAX,H,RARRAY)
        IMPLICIT NONE
        INTEGER N,I
        DOUBLE PRECISION RMIN,RMAX,H
        DOUBLE PRECISION RARRAY(N+2)

C       N INTERIOR POINTS AND TWO BOUNDARY POINTS 
C       [XMIN, ..... N POINTS ....., XMAX]


        IF (N.LE.0) THEN
            WRITE(*,*) "N LE 0. INVALID ARRAY SIZE"
            STOP
        ENDIF

        DO I = 1,N+2,1
            RARRAY(I) = RMIN + (DBLE(I) - 1D0)*H
        ENDDO
        RARRAY(N+2) = RMAX

        RETURN
      END