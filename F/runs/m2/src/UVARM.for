       SUBROUTINE UVARM(UVAR,DIRECT,T,TIME,DTIME,CMNAME,ORNAME,
     1 NUVARM,NOEL,NPT,LAYER,KSPT,KSTEP,KINC,NDI,NSHR,COORD,
     2 JMAC,JMATYP,MATLAYO,LACCFLA)
       INCLUDE 'ABA_PARAM.INC'
C
       INCLUDE 'Brick_post.blc'

       CHARACTER*80 CMNAME,ORNAME
       DIMENSION UVAR(NUVARM),DIRECT(3,3),T(3,3),TIME(2)
       DIMENSION JMAC(*),JMATYP(*),COORD(*)

       ! nbel = 3680 (Dummy/Overlay eleman sayısı)
       ! UEL elemanları nbel+1'den (3681) başlar ve 
       ! streslerini Brick_stress(JELEM-nbel,...) konumuna yazar.
       
       ! Overlay elemanları (1-3680) stresleri göstermek için:
       IF (NOEL .LE. nbel) THEN
           ! Örn: Eleman 1, Brick_stress(1,...) verisini okur.
           UVAR(1) = Brick_stress(NOEL,NPT,1)
           UVAR(2) = Brick_stress(NOEL,NPT,2)
           UVAR(3) = Brick_stress(NOEL,NPT,3)
           UVAR(4) = Brick_stress(NOEL,NPT,4)
           UVAR(5) = Brick_stress(NOEL,NPT,5)
           UVAR(6) = Brick_stress(NOEL,NPT,6)
       ELSE
           ! UEL elemanlarının kendisi (3681+) field output'ta 
           ! UVARM göstermesine gerek yok (zaten dummy'ler üstünde)
           DO I = 1, 6
               UVAR(I) = 0.0D0
           END DO
       END IF

       RETURN
       END
