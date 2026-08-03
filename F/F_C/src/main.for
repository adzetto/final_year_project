
      include 'material_laws.for'
      include 'brick_element.for'
      include 'UVARM.for'


      SUBROUTINE UEL(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     1 PROPS,NPROPS,COORDS,MCRD,NNODE,U,DU,V,A,JTYPE,TIME,DTIME,
     2 KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,PREDEF,NPREDF,
     3 LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,NJPROP,PERIOD)

      INCLUDE 'ABA_PARAM.INC'

      DIMENSION RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1 SVARS(*),ENERGY(8),COORDS(MCRD,NNODE),U(NDOFEL),
     2 DU(MLVARX,*),V(NDOFEL),A(NDOFEL),TIME(2),PARAMS(*),
     3 JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4 PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(*)

      integer i, j, inode, ndx, matid, ifail
      real*8 Xref(3,8), Xcur(3,8), matprops(3)
      real*8 fe(24), ke(24,24)

      ENERGY(2) = 0.0d0

      PNEWDT = 1.0d0

c     zero outputs
      do i = 1, NDOFEL
         RHS(i,1) = 0.0d0

         do j = 1, NDOFEL
            AMATRX(i,j) = 0.0d0
         enddo

      enddo


c     material
      matid = JPROPS(1)
      matprops(1) = PROPS(1)
      matprops(2) = PROPS(2)
c     props(3) = kappa (bulk modulus)
      matprops(3) = PROPS(3)

c     coordinates
      do inode = 1, 8
         ndx = 3*(inode-1)
         Xref(1,inode) = COORDS(1,inode)
         Xref(2,inode) = COORDS(2,inode)
         Xref(3,inode) = COORDS(3,inode)
         Xcur(1,inode) = COORDS(1,inode) + U(ndx+1)
         Xcur(2,inode) = COORDS(2,inode) + U(ndx+2)
         Xcur(3,inode) = COORDS(3,inode) + U(ndx+3)
      enddo



c     calc element

      call elem_calc(JELEM, matid, matprops, Xref, Xcur, fe, ke, ifail)
   

c     RHS = -f_int
      if (LFLAGS(3).eq.1 .or. LFLAGS(3).eq.5) then
         do i = 1, NDOFEL
            RHS(i,1) = -fe(i)
         enddo
      endif

c     AMATRX = ke
      if (LFLAGS(3).eq.1 .or. LFLAGS(3).eq.2) then
         do i = 1, NDOFEL
            do j = 1, NDOFEL
               AMATRX(i,j) = ke(i,j)
            enddo
         enddo
      endif

      RETURN
      END


