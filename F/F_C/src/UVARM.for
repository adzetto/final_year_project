       SUBROUTINE UVARM(UVAR,DIRECT,T,TIME,DTIME,CMNAME,ORNAME,
     1 NUVARM,NOEL,NPT,LAYER,KSPT,KSTEP,KINC,NDI,NSHR,COORD,
     2 JMAC,JMATYP,MATLAYO,LACCFLA)
       INCLUDE 'ABA_PARAM.INC'
C
       INCLUDE 'Brick_post.blc'

       CHARACTER*80 CMNAME,ORNAME
       DIMENSION UVAR(NUVARM),DIRECT(3,3),T(3,3),TIME(2)
       DIMENSION JMAC(*),JMATYP(*),COORD(*)

       
       IF (NOEL .LE. nbel) THEN

           UVAR(1) = Brick_stress(NOEL,NPT,1)
           UVAR(2) = Brick_stress(NOEL,NPT,2)
           UVAR(3) = Brick_stress(NOEL,NPT,3)
           UVAR(4) = Brick_stress(NOEL,NPT,4)
           UVAR(5) = Brick_stress(NOEL,NPT,5)
           UVAR(6) = Brick_stress(NOEL,NPT,6)
           UVAR(7)  = Brick_sdev(NOEL,NPT,1)
           UVAR(8)  = Brick_sdev(NOEL,NPT,2)
           UVAR(9)  = Brick_sdev(NOEL,NPT,3)
           UVAR(10) = Brick_sdev(NOEL,NPT,4)
           UVAR(11) = Brick_sdev(NOEL,NPT,5)
           UVAR(12) = Brick_sdev(NOEL,NPT,6)
           UVAR(13) = Brick_press(NOEL)
           UVAR(14) = Brick_jbar(NOEL)
       ELSE
           DO I = 1, NUVARM
               UVAR(I) = 0.0D0
           END DO
       END IF

       RETURN
       END
