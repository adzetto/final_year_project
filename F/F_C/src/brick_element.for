c ELEMENT LEVEL CALCULATION



c det of 3x3 matrix
      subroutine mat_det(A, detA)
      implicit none

      real*8 A(3,3), detA

      detA = A(1,1)*(A(2,2)*A(3,3)
     >     - A(2,3)*A(3,2))
     >     - A(1,2)*(A(2,1)*A(3,3)
     >     - A(2,3)*A(3,1))
     >     + A(1,3)*(A(2,1)*A(3,2)
     >     - A(2,2)*A(3,1))

      return
      end

c inverse of 3x3 matrix
c INFO: 0=OK, 1=FAIL
      subroutine mat_inv(A, Ainv, INFO)
      implicit none

      integer INFO
      real*8 A(3,3), Ainv(3,3), detA

      call mat_det(A, detA)

      if (dabs(detA) .lt. 1.0d-12) then
         INFO = 1
         return
      endif
      
      INFO = 0

      Ainv(1,1) = (A(2,2)*A(3,3) - A(2,3)*A(3,2)) / detA
      Ainv(1,2) = (A(1,3)*A(3,2) - A(1,2)*A(3,3)) / detA
      Ainv(1,3) = (A(1,2)*A(2,3) - A(1,3)*A(2,2)) / detA
      Ainv(2,1) = (A(2,3)*A(3,1) - A(2,1)*A(3,3)) / detA
      Ainv(2,2) = (A(1,1)*A(3,3) - A(1,3)*A(3,1)) / detA
      Ainv(2,3) = (A(1,3)*A(2,1) - A(1,1)*A(2,3)) / detA
      Ainv(3,1) = (A(2,1)*A(3,2) - A(2,2)*A(3,1)) / detA
      Ainv(3,2) = (A(1,2)*A(3,1) - A(1,1)*A(3,2)) / detA
      Ainv(3,3) = (A(1,1)*A(2,2) - A(1,2)*A(2,1)) / detA

      return
      end

c voight notation converter for 3x3 matrixes to 6x1 vector.
c here we just implemented for symmetric tensorts
c but it can be easly extended to non-symmetric tensors if needed
c k: 1,2,3,4,5,6--->ii,jj: 11,22,33,12,13,23
      subroutine voigt_ij(k, ii, jj)
      integer k, ii, jj
      if (k .eq. 1) then
         ii = 1
         jj = 1
      else if (k .eq. 2) then
         ii = 2
         jj = 2
      else if (k .eq. 3) then
         ii = 3
         jj = 3
      else if (k .eq. 4) then
         ii = 1
         jj = 2
      else if (k .eq. 5) then
         ii = 1
         jj = 3
      else
         ii = 2
         jj = 3
      endif
      return
      end




c shape functions and derivatives calculation start



c dN_dxi: shape function derivatives at point (xi,eta,zeta)
c Output: dNdxi(3,8) here dNdxi(i,a)=dN_a/dxi_i
      subroutine dN_dxi(xi, eta, zeta, dNdxi)
      implicit none

      real*8 xi, eta, zeta, dNdxi(3,8)
      real*8 xp, xm, ep, em, zp, zm

      xp = 1.0d0 + xi
      xm = 1.0d0 - xi

      ep = 1.0d0 + eta
      em = 1.0d0 - eta
      
      zp = 1.0d0 + zeta
      zm = 1.0d0 - zeta

      dNdxi(1,1) = -0.125d0 * em * zm
      dNdxi(1,2) =  0.125d0 * em * zm
      dNdxi(1,3) =  0.125d0 * ep * zm
      dNdxi(1,4) = -0.125d0 * ep * zm
      dNdxi(1,5) = -0.125d0 * em * zp
      dNdxi(1,6) =  0.125d0 * em * zp
      dNdxi(1,7) =  0.125d0 * ep * zp
      dNdxi(1,8) = -0.125d0 * ep * zp

      dNdxi(2,1) = -0.125d0 * xm * zm
      dNdxi(2,2) = -0.125d0 * xp * zm
      dNdxi(2,3) =  0.125d0 * xp * zm
      dNdxi(2,4) =  0.125d0 * xm * zm
      dNdxi(2,5) = -0.125d0 * xm * zp
      dNdxi(2,6) = -0.125d0 * xp * zp
      dNdxi(2,7) =  0.125d0 * xp * zp
      dNdxi(2,8) =  0.125d0 * xm * zp

      dNdxi(3,1) = -0.125d0 * xm * em
      dNdxi(3,2) = -0.125d0 * xp * em
      dNdxi(3,3) = -0.125d0 * xp * ep
      dNdxi(3,4) = -0.125d0 * xm * ep
      dNdxi(3,5) =  0.125d0 * xm * em
      dNdxi(3,6) =  0.125d0 * xp * em
      dNdxi(3,7) =  0.125d0 * xp * ep
      dNdxi(3,8) =  0.125d0 * xm * ep

      return
      end




c gauss_pts: 8 gauss points at plusminus1/sqrt(3), weight=1.0

      subroutine gauss_pts(gp, wt)
      implicit none

      real*8 gp(8,3), wt(8), s
      integer i

      s = 1.0d0 / dsqrt(3.0d0)

      gp(1,1) = -s
      gp(1,2) = -s
      gp(1,3) = -s
      gp(2,1) =  s
      gp(2,2) = -s
      gp(2,3) = -s
      gp(3,1) =  s
      gp(3,2) =  s
      gp(3,3) = -s
      gp(4,1) = -s
      gp(4,2) =  s
      gp(4,3) = -s
      gp(5,1) = -s
      gp(5,2) = -s
      gp(5,3) =  s
      gp(6,1) =  s
      gp(6,2) = -s
      gp(6,3) =  s
      gp(7,1) =  s
      gp(7,2) =  s
      gp(7,3) =  s
      gp(8,1) = -s
      gp(8,2) =  s
      gp(8,3) =  s

      do i = 1, 8
         wt(i) = 1.0d0
      enddo

      return
      end









c ELEMENT BASED CALCULATIONS START


c INPUT: JELEM, MATID, props, Xref, Xcur
c OUTPUT: fe, ke
c LOCAL VARIABLES:
c gp, wt, xi, eta, zeta, dNdxi, dNX0, dNdx
c J0, J0inv, detJ0
c F, Finv, detF, bb, sigma, c_spatial, D, BT, dv, coef, mu, lambda
c here the stiffness and c related local variables called from the material_laws.for
c INFO: 0=OK, 1=invalid material id,
c 10*igp+1=singular J0, 10*igp+2=detF less than 1e-12, 10*igp+3=singular F,
c 100+igp=material failed

      subroutine elem_calc(JELEM, MATID, props, Xref, Xcur, fe, ke, INFO)
      implicit none
      INCLUDE 'Brick_post.blc'
      integer JELEM, MATID, INFO
      real*8 props(3), Xref(3,8), Xcur(3,8)
      real*8 fe(24), ke(24,24)

c     local variables
      real*8 gp(8,3), wt(8), xi, eta, zeta
      real*8 dNdxi(3,8), dNX0(3,8), dNdx(3,8)
      real*8 J0(3,3), J0inv(3,3), detJ0
      real*8 F(3,3), Finv(3,3), detF, bb(3,3)
      real*8 sigma(3,3), sig6(6), c_spatial(3,3,3,3), D(6,6)
      real*8 BT(24,6), dv, coef
      real*8 mu, lambda

c     igp      : gauss point loop index (1 to 8)
c     i,j,k    : general loop indices for 3x3 matrix operations
c     p,q      : loop indices for voigt notation (1 to 6)
c     a,b      : loop indices for element nodes (1 to 8)
c     ra,rb    : row indices for ke matrix: ra = 3*(a-1), 3DOF for each node
c     ifail    : error flag from subroutines (mat_inv, material models)
c     ii,jj,kk,ll : voigt notation indices voigt_ij()
      integer igp, i, j, k, p, q, a, b, ra, rb, ifail
      integer ii, jj, kk, ll

c     mean dilatation (nearly incompressible) needs two passes over the
c     gauss points, so it is handled by its own routine
      if (MATID .eq. 4) then
         call elem_mean_dilatation(JELEM, MATID, props, Xref, Xcur,
     >                             fe, ke, INFO)
         return
      endif

      INFO = 0
      mu = props(1)
      lambda = props(2)


c      write(*,*) 'UEL elem=', JELEM, ' matid=', MATID


c     initialize outputs
      do i = 1, 24
         fe(i) = 0.0d0
         do j = 1, 24
            ke(i,j) = 0.0d0
         enddo
      enddo

















c     call gauss points
      call gauss_pts(gp, wt)


c     ========== GAUSS POINT LOOP START ==========
      do igp = 1, 8

         xi   = gp(igp, 1)
         eta  = gp(igp, 2)
         zeta = gp(igp, 3)

c        call shape function derivatives
         call dN_dxi(xi, eta, zeta, dNdxi)


c        J0 = dX/dxi
         do i = 1, 3
            do j = 1, 3
               
               J0(i,j) = 0.0d0
               
               do a = 1, 8
                  J0(i,j) = J0(i,j) + dNdxi(i,a)*Xref(j,a)
               enddo
            
            enddo
         enddo

         call mat_det(J0, detJ0)
         

         
         
         call mat_inv(J0, J0inv, ifail)



c        material gradient: dN/dX = J0^-1 * dN/dxi
         do a = 1, 8
            do i = 1, 3
               
               dNX0(i,a) = 0.0d0
               do j = 1, 3
                  dNX0(i,a) = dNX0(i,a) + J0inv(i,j)*dNdxi(j,a)
               enddo
            
            enddo
         enddo


c        deformation gradient: F = dx/dX
         do i = 1, 3
            do j = 1, 3
               
               F(i,j) = 0.0d0
               do a = 1, 8
                  F(i,j) = F(i,j) + Xcur(i,a)*dNX0(j,a)
               enddo
            
            enddo
         enddo

         call mat_det(F, detF)
         



c        spatial gradient: dN/dx = F^{-T} * dN/dX
         call mat_inv(F, Finv, ifail)

         
      
         
         do a = 1, 8
            do i = 1, 3
               dNdx(i,a) = 0.0d0
               do j = 1, 3
                  dNdx(i,a) = dNdx(i,a) + Finv(j,i)*dNX0(j,a)
               enddo
            enddo
         enddo





c        material models
         if (MATID .eq. 1) then


            do i = 1, 3
               do j = 1, 3

                  bb(i,j) = 0.0d0
                  do k = 1, 3
                     bb(i,j) = bb(i,j) + F(i,k)*F(j,k)
                  enddo

               enddo
            enddo

            call neo_hookean(mu, lambda, detF, bb, sigma, c_spatial, ifail)


            else if (MATID .eq. 2) then
               call st_venant(mu, lambda, F, detF, sigma, c_spatial, ifail)

            else if (MATID .eq. 3) then

               do i = 1, 3
                  do j = 1, 3

                     bb(i,j) = 0.0d0
                     do k = 1, 3
                        bb(i,j) = bb(i,j) + F(i,k)*F(j,k)
                     enddo

                  enddo
               enddo

               call neo_hookean_abaqus(mu, lambda, detF, bb,
     >                              sigma, c_spatial, ifail)

         endif




c        tensor notation to voigt notation
c        (compressible materials carry no pressure split: p=0, sdev=sigma)
         nbel = 3680
         Brick_press(JELEM-nbel) = 0.0d0
         Brick_jbar(JELEM-nbel)  = detF
         do p = 1, 6
            call voigt_ij(p, ii, jj)
            sig6(p) = sigma(ii, jj)
            Brick_stress(JELEM-nbel,igp,p) = sigma(ii, jj)
            Brick_sdev(JELEM-nbel,igp,p)   = sigma(ii, jj)
         enddo

c        c_spatial to D matrix
         do p = 1, 6
            call voigt_ij(p, ii, jj)

            do q = 1, 6
               call voigt_ij(q, kk, ll)
               D(p,q) = c_spatial(ii,jj,kk,ll)
            enddo

         enddo

c        B matrix's transpose
         do i = 1, 24

            do j = 1, 6
               BT(i,j) = 0.0d0
            enddo
         
         enddo
         


         do a = 1, 8
            ra = 3*(a-1)

            BT(ra+1, 1) = dNdx(1,a)
            BT(ra+2, 2) = dNdx(2,a)
            BT(ra+3, 3) = dNdx(3,a)
            BT(ra+1, 4) = dNdx(2,a)
            BT(ra+2, 4) = dNdx(1,a)
            BT(ra+1, 5) = dNdx(3,a)
            BT(ra+3, 5) = dNdx(1,a)
            BT(ra+2, 6) = dNdx(3,a)
            BT(ra+3, 6) = dNdx(2,a)

         enddo



c        volume element formulation
         dv = wt(igp) * detJ0 * detF

c        internal force calculation: fe = int(BT * sigma)dv
         do i = 1, 24
            do p = 1, 6
               fe(i) = fe(i) + dv * BT(i,p) * sig6(p)
            enddo
         enddo

c        material stiffness: Kc = integral(BT * D * B)dv

         do i = 1, 24
            do j = 1, 24
               do p = 1, 6
                  do q = 1, 6

                     ke(i,j) = ke(i,j) + dv*BT(i,p)*D(p,q)*BT(j,q)

                  enddo
               enddo
            enddo
         enddo

c        geometric stiffness
         do a = 1, 8

            ra = 3*(a-1)
            
            do b = 1, 8
            
               rb = 3*(b-1)
               coef = 0.0d0
            
               do i = 1, 3
                  do j = 1, 3
            
                     coef = coef + dNdx(i,a)*sigma(i,j)*dNdx(j,b)
            
                  enddo
               enddo
            
               coef = coef * dv
               ke(ra+1, rb+1) = ke(ra+1, rb+1) + coef
               ke(ra+2, rb+2) = ke(ra+2, rb+2) + coef
               ke(ra+3, rb+3) = ke(ra+3, rb+3) + coef
            enddo
         enddo

      enddo

c     ========== END OF THE GAUSS LOOP ==========

      return
      end













c MEAN DILATATION METHOD
c INPUT: JELEM, MATID, props, Xref, Xcur
c OUTPUT: fe, ke
      subroutine elem_mean_dilatation(JELEM, MATID, props, Xref, Xcur,
     >                                fe, ke, INFO)
      implicit none
      INCLUDE 'Brick_post.blc'
      integer JELEM, MATID, INFO
      real*8 props(3), Xref(3,8), Xcur(3,8)
      real*8 fe(24), ke(24,24)

c     local variables
      real*8 gp(8,3), wt(8), xi, eta, zeta
      real*8 dNdxi(3,8), dNX0(3,8), dNdx(3,8)
      real*8 J0(3,3), J0inv(3,3), detJ0
      real*8 F(3,3), Finv(3,3), detF, bb(3,3)
      real*8 sigdev(3,3), sigma(3,3), sig6(6)
      real*8 c_hat(3,3,3,3), c_spatial(3,3,3,3), D(6,6)
      real*8 BT(24,6), dv, coef
      real*8 mu, kappa, Vref, vcur, Jbar, pbar, kbar

c     per gauss point storage carried from pass 1 to pass 2
      real*8 dNdx_s(3,8,8), bb_s(3,3,8), detF_s(8), dv_s(8)

      real*8 gradNbar(24)
      real*8 dij, dkl, dik, djl, dil, djk

      integer igp, i, j, k, l, p, q, a, b, ra, rb, ifail
      integer ii, jj, kk, ll

      INFO = 0
      mu = props(1)
      kappa = props(3)


c     initialize
      do i = 1, 24
         fe(i) = 0.0d0
         do j = 1, 24
            ke(i,j) = 0.0d0
         enddo
      enddo


c     call gauss points
      call gauss_pts(gp, wt)


c     reference and current volumes
      Vref = 0.0d0
      vcur = 0.0d0

      do igp = 1, 8

         xi   = gp(igp, 1)
         eta  = gp(igp, 2)
         zeta = gp(igp, 3)

         call dN_dxi(xi, eta, zeta, dNdxi)

c        J0 = dX/dxi
         do i = 1, 3
            do j = 1, 3
               J0(i,j) = 0.0d0
               do a = 1, 8
                  J0(i,j) = J0(i,j) + dNdxi(i,a)*Xref(j,a)
               enddo
            enddo
         enddo

         call mat_det(J0, detJ0)
         call mat_inv(J0, J0inv, ifail)
         if (ifail .ne. 0) then
            INFO = 10*igp + 1
            return
         endif

c        material gradient: dN/dX = J0^-1 * dN/dxi
         do a = 1, 8
            do i = 1, 3
               dNX0(i,a) = 0.0d0
               do j = 1, 3
                  dNX0(i,a) = dNX0(i,a) + J0inv(i,j)*dNdxi(j,a)
               enddo
            enddo
         enddo

c        deformation gradient: F = dx/dX
         do i = 1, 3
            do j = 1, 3
               F(i,j) = 0.0d0
               do a = 1, 8
                  F(i,j) = F(i,j) + Xcur(i,a)*dNX0(j,a)
               enddo
            enddo
         enddo

         call mat_det(F, detF)
         if (detF .lt. 1.0d-12) then
            INFO = 10*igp + 2
            return
         endif

c        spatial gradient: dN/dx = F^{-T} * dN/dX
         call mat_inv(F, Finv, ifail)
         if (ifail .ne. 0) then
            INFO = 10*igp + 3
            return
         endif

         do a = 1, 8
            do i = 1, 3
               dNdx(i,a) = 0.0d0
               do j = 1, 3
                  dNdx(i,a) = dNdx(i,a) + Finv(j,i)*dNX0(j,a)
               enddo
            enddo
         enddo

c        left cauchy-green: b = F*F^T
         do i = 1, 3
            do j = 1, 3
               bb(i,j) = 0.0d0
               do k = 1, 3
                  bb(i,j) = bb(i,j) + F(i,k)*F(j,k)
               enddo
            enddo
         enddo

c        store kinematics
         do a = 1, 8
            do i = 1, 3
               dNdx_s(i,a,igp) = dNdx(i,a)
            enddo
         enddo
         do i = 1, 3
            do j = 1, 3
               bb_s(i,j,igp) = bb(i,j)
            enddo
         enddo
         detF_s(igp) = detF
         dv_s(igp)   = wt(igp) * detJ0 * detF

c        accumulate reference and current element volumes
         Vref = Vref + wt(igp) * detJ0
         vcur = vcur + wt(igp) * detJ0 * detF

      enddo


c     mean dilatation ratio and element constant pressure
      Jbar = vcur / Vref
      pbar = kappa * (Jbar - 1.0d0)

c     store element constants for post-processing
      nbel = 3680
      Brick_jbar(JELEM-nbel)  = Jbar
      Brick_press(JELEM-nbel) = pbar



c     stresses, internal forces and tangent stiffness
      do i = 1, 24
         gradNbar(i) = 0.0d0
      enddo

      do igp = 1, 8

c        recover stored kinematics
         do a = 1, 8
            do i = 1, 3
               dNdx(i,a) = dNdx_s(i,a,igp)
            enddo
         enddo
         do i = 1, 3
            do j = 1, 3
               bb(i,j) = bb_s(i,j,igp)
            enddo
         enddo
         detF = detF_s(igp)
         dv   = dv_s(igp)

c        deviatoric stress sigma' and deviatoric tangent c_hat
         call nh_dev(mu, detF, bb, sigdev, c_hat, ifail)
         if (ifail .ne. 0) then
            INFO = 100 + igp
            return
         endif

c        full cauchy stress: sigma = sigma' + pbar*I
         do i = 1, 3
            do j = 1, 3
               dij = 0.0d0
               if (i .eq. j) dij = 1.0d0
               sigma(i,j) = sigdev(i,j) + pbar*dij
            enddo
         enddo

c        spatial elasticity tensor: c = c_hat + c_p   (c_p uses pbar)
         do i = 1, 3
            do j = 1, 3

               dij = 0.0d0
               if (i .eq. j) dij = 1.0d0

               do k = 1, 3
                  do l = 1, 3

                     dkl = 0.0d0
                     dik = 0.0d0
                     djl = 0.0d0
                     dil = 0.0d0
                     djk = 0.0d0

                     if (k .eq. l) dkl = 1.0d0
                     if (i .eq. k) dik = 1.0d0
                     if (j .eq. l) djl = 1.0d0
                     if (i .eq. l) dil = 1.0d0
                     if (j .eq. k) djk = 1.0d0

                     c_spatial(i,j,k,l) = c_hat(i,j,k,l)
     >                  + pbar*(dij*dkl - dik*djl - dil*djk)

                  enddo
               enddo
            enddo
         enddo

c        store stresses for post-processing
         nbel = 3680
         do p = 1, 6
            call voigt_ij(p, ii, jj)
            sig6(p) = sigma(ii, jj)
            Brick_stress(JELEM-nbel,igp,p) = sigma(ii, jj)
            Brick_sdev(JELEM-nbel,igp,p)   = sigdev(ii, jj)
         enddo

c        c_spatial to D matrix
         do p = 1, 6
            call voigt_ij(p, ii, jj)
            do q = 1, 6
               call voigt_ij(q, kk, ll)
               D(p,q) = c_spatial(ii,jj,kk,ll)
            enddo
         enddo

c        B matrix's transpose
         do i = 1, 24
            do j = 1, 6
               BT(i,j) = 0.0d0
            enddo
         enddo

         do a = 1, 8
            ra = 3*(a-1)

            BT(ra+1, 1) = dNdx(1,a)
            BT(ra+2, 2) = dNdx(2,a)
            BT(ra+3, 3) = dNdx(3,a)
            BT(ra+1, 4) = dNdx(2,a)
            BT(ra+2, 4) = dNdx(1,a)
            BT(ra+1, 5) = dNdx(3,a)
            BT(ra+3, 5) = dNdx(1,a)
            BT(ra+2, 6) = dNdx(3,a)
            BT(ra+3, 6) = dNdx(2,a)

         enddo

c        internal force: fe = int(BT * sigma)dv
         do i = 1, 24
            do p = 1, 6
               fe(i) = fe(i) + dv * BT(i,p) * sig6(p)
            enddo
         enddo

c        material stiffness: Kc = int(BT * D * B)dv
         do i = 1, 24
            do j = 1, 24
               do p = 1, 6
                  do q = 1, 6
                     ke(i,j) = ke(i,j) + dv*BT(i,p)*D(p,q)*BT(j,q)
                  enddo
               enddo
            enddo
         enddo

c        geometric stiffness (uses full sigma = sigma' + pbar*I)
         do a = 1, 8
            ra = 3*(a-1)
            do b = 1, 8
               rb = 3*(b-1)
               coef = 0.0d0
               do i = 1, 3
                  do j = 1, 3
                     coef = coef + dNdx(i,a)*sigma(i,j)*dNdx(j,b)
                  enddo
               enddo
               coef = coef * dv
               ke(ra+1, rb+1) = ke(ra+1, rb+1) + coef
               ke(ra+2, rb+2) = ke(ra+2, rb+2) + coef
               ke(ra+3, rb+3) = ke(ra+3, rb+3) + coef
            enddo
         enddo

c        accumulate the volume integral of grad(N): INT grad(N) dv
c        (divided by v after the loop to give the mean gradient gradNbar)
         do a = 1, 8
            ra = 3*(a-1)
            gradNbar(ra+1) = gradNbar(ra+1) + dNdx(1,a)*dv
            gradNbar(ra+2) = gradNbar(ra+2) + dNdx(2,a)*dv
            gradNbar(ra+3) = gradNbar(ra+3) + dNdx(3,a)*dv
         enddo

      enddo


c     mean dilatation stiffness
c     gradNbar = (1/v) INT grad(N) dv volume-averaged spatial gradient
c     kbar = kappa * v/V modified bulk modulus (kappa-bar)
c     K_kappa = kbar * v * gradNbar (x) gradNbar
      do i = 1, 24
         gradNbar(i) = gradNbar(i) / vcur
      enddo
      kbar = kappa * vcur / Vref
      do i = 1, 24
         do j = 1, 24
            ke(i,j) = ke(i,j) + kbar*vcur*gradNbar(i)*gradNbar(j)
         enddo
      enddo

      return
      end


