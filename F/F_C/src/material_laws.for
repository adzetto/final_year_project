c MATERIAL MODELS

c compressible neo-Hookean
c psi=(mu/2)(I1-3)-mu*ln(J)+(lambda/2)(ln(J))^2
c input: mu, lambda, lame constants
c     J, det(F)
c     bb, left cauchy-green tensor = F*F^T
c output: sigma, Cauchy stress
c     c_spatial, elasticity tensor in spatial configuration

      subroutine neo_hookean(mu,lambda,detJ,bb,sigma,c_spatial,INFO)
      implicit none

      integer INFO, i, j, k, l

      real*8 mu, lambda, detJ, bb(3,3)
      real*8 sigma(3,3), c_spatial(3,3,3,3)
      real*8 lnJ, lambdaPrime, muPrime, dij, dkl, Isym

      INFO = 0
      if (detJ .lt. 1.0d-12) then
         INFO = 1
         return
      endif

      lnJ = dlog(detJ)
      lambdaPrime = lambda / detJ
      muPrime = (mu - lambda*lnJ) / detJ

c     sigma=(mu/detJ)*(b-I)+(lambda*lnJ/detJ)*I
      do i = 1, 3
         do j = 1, 3

            dij = 0.0d0

            if (i .eq. j) then
               dij = 1.0d0
            endif

            sigma(i,j) = (mu/detJ)*(bb(i,j)-dij)+lambdaPrime*lnJ*dij

         enddo
      enddo

c     c_ijkl = (lambda/J)*delta_ij*delta_kl + (mu/J)*(delta_ik*delta_jl + delta_il*delta_jk)
      do i = 1, 3
         do j = 1, 3
            
            dij = 0.0d0

            if (i .eq. j) then
               dij = 1.0d0
            endif

            do k = 1, 3
               do l = 1, 3

                  dkl = 0.0d0
                  
                  if (k .eq. l) then
                     dkl = 1.0d0
                  endif


                  Isym = 0.0d0
                  
                  if (i.eq.k .and. j.eq.l) then
                     Isym = Isym + 0.5d0
                  endif

                  if (i.eq.l .and. j.eq.k) then
                     Isym = Isym + 0.5d0
                  endif
                  
                  c_spatial(i,j,k,l) = lambdaPrime*dij*dkl
     >                        + 2.0d0*muPrime*Isym

               enddo
            enddo
         enddo
      enddo

      return
      end



c st_venant: st. venant-kirchoff
c E = 0.5*(C-I), S = lambda*tr(E)*I + 2*mu*E
c
c input: mu, lambda, lame constants
c        F, deformation gradient
c        J, det(F)
c output: sigma, cauchy stress
c         c_spatial, elasticity tensor in spatial configuration

      subroutine st_venant(mu, lambda, F, detJ, sigma, c_spatial, INFO)
      implicit none

      integer INFO, i, j, k, l, I1, J1, K1, L1

      real*8 mu, lambda, F(3,3), detJ

      real*8 sigma(3,3), c_spatial(3,3,3,3)


      real*8 krdelta(3,3), C(3,3), E(3,3), S(3,3), sigma_temp(3,3), 
     >       c_mat(3,3,3,3)
      real*8 trE, dij, dkl, dik, djl, dil, djk

      INFO = 0
      if (detJ .lt. 1.0d-16) then
         INFO = 1
         return
      endif

      do i=1,3
         do j=1,3
            krdelta(i,j) = 0.0
            C(i,j) = 0.0d0
        enddo
      enddo

      krdelta(1,1) = 1.0
      krdelta(2,2) = 1.0
      krdelta(3,3) = 1.0

c     C = F^T * F
      do i = 1, 3
         do j = 1, 3 
            do k = 1, 3
               C(i,j) = C(i,j) + F(k,i)*F(k,j)
            enddo
         enddo
      enddo

c     E = 0.5*(C - I)
      do i = 1, 3
         do j = 1, 3

            E(i,j) = 0.5d0*( C(i,j) - krdelta(i,j) )

c            if (i .eq. j) then 
c            E(i,j) = E(i,j) - 0.5d0
c            endif

         enddo
      enddo

c     S = lambda*tr(E)*I + 2*mu*E
      trE = E(1,1) + E(2,2) + E(3,3)
      
      do i = 1, 3
         do j = 1, 3

            S(i,j) = 2.0d0*mu*E(i,j)

            if (i .eq. j) then
               S(i,j) = S(i,j) + lambda*trE
            endif

         enddo
      enddo

c     sigma = (1/J)*F*S*F^T
      do i = 1, 3
         do j = 1, 3

            sigma_temp(i,j) = 0.0d0
            do k = 1, 3
               sigma_temp(i,j) = sigma_temp(i,j) + F(i,k)*S(k,j)
            enddo

         enddo
      enddo


      do i = 1, 3
         do j = 1, 3

            sigma(i,j) = 0.0d0
            do k = 1, 3
               sigma(i,j) = sigma(i,j) + sigma_temp(i,k)*F(j,k)
            enddo
            sigma(i,j) = sigma(i,j) / detJ

         enddo
      enddo

c     reference elasticity
      do I1 = 1, 3
         do J1 = 1, 3

            dij = 0.0d0
            if (I1 .eq. J1) then
               dij = 1.0d0
            endif

            do K1 = 1, 3
               do L1 = 1, 3

                  dkl = 0.0d0
                  dik = 0.0d0
                  djl = 0.0d0
                  dil = 0.0d0
                  djk = 0.0d0

                  if (K1 .eq. L1) then
                     dkl = 1.0d0
                  endif

                  if (I1 .eq. K1) then
                     dik = 1.0d0
                  endif

                  if (J1 .eq. L1) then
                     djl = 1.0d0
                  endif

                  if (I1 .eq. L1) then
                     dil = 1.0d0
                  endif
                  
                  if (J1 .eq. K1) then
                     djk = 1.0d0
                  endif

                  c_mat(I1,J1,K1,L1) = lambda*dij*dkl + mu*(dik*djl+dil*djk)
               
               enddo
            enddo
         enddo
      enddo

c     push forward the elasticity tensor
c     c_spatial(i,j,k,l) = F(i,I1)*F(j,J1)*c_mat(I1,J1,K1,L1)*F(k,K1)*F(l,L1)/detJ
      do i = 1, 3
         do j = 1, 3
            do k = 1, 3
               do l = 1, 3


                  c_spatial(i,j,k,l) = 0.0d0

                  do I1 = 1, 3
                     do J1 = 1, 3
                        do K1 = 1, 3
                           do L1 = 1, 3

                              c_spatial(i,j,k,l) = c_spatial(i,j,k,l)
     >                           + F(i,I1)*F(j,J1)*c_mat(I1,J1,K1,L1)
     >                           * F(k,K1)*F(l,L1)

                           enddo
                        enddo
                     enddo
                  enddo


                  c_spatial(i,j,k,l) = c_spatial(i,j,k,l) / detJ

               
               enddo
            enddo
         enddo
      enddo

      return
      end











      subroutine neo_hookean_abaqus(mu, lambda, detJ, bb,
     >                           sigma, c_spatial, INFO)
      implicit none


      integer INFO,i,j,k,l
      real*8 mu,lambda,detJ,bb(3,3)
      real*8 sigma(3,3),c_spatial(3,3,3,3)
      real*8 C10,K0,J23i,kap,trbb
      real*8 bbar(3,3),dij,dkl,dik,djl,dil,djk
      real*8 trbbar



      C10=0.5d0*mu
      K0=lambda+(2.0d0/3.0d0)*mu


      J23i=detJ**(-2.0d0/3.0d0)
      kap=2.0d0*C10/detJ

      
      trbbar = 0.0d0
      do i=1,3
         do j=1,3
            bbar(i,j)=J23i*bb(i,j)
         enddo
         trbbar=trbbar+bbar(i,i)
      enddo




      do i=1,3
         do j=1,3
            
            dij = 0.0d0
            if(i.eq.j)dij=1.0d0

            sigma(i,j)=kap*(bbar(i,j)-(1.0d0/3.0d0)*trbbar*dij)
     >                   + K0*(detJ-1.0d0)*dij
         enddo
      enddo


      do i=1,3
         do j=1,3

            dij=0.0d0
            if(i.eq.j)dij=1.0d0

            do k=1,3
               do l=1,3

                  dkl=0.0d0
                  dik=0.0d0
                  djl=0.0d0
                  dil=0.0d0
                  djk=0.0d0

                  if(k.eq.l)dkl=1.0d0
                  if(i.eq.k)dik=1.0d0
                  if(j.eq.l)djl=1.0d0
                  if(i.eq.l)dil=1.0d0
                  if(j.eq.k)djk=1.0d0


                  c_spatial(i,j,k,l) =
     >                -(2.0d0/3.0d0)*kap*(bbar(i,j)*dkl+dij*bbar(k,l))
     >                +(2.0d0/9.0d0)*kap*trbbar*dij*dkl
     >                +(1.0d0/3.0d0)*kap*trbbar*(dik*djl+dil*djk)
     >                +K0*(2.0d0*detJ-1.0d0)*dij*dkl
     >                -K0*(detJ-1.0d0)*(dik*djl+dil*djk)


               enddo
            enddo
         enddo
      enddo

      return
      end




c deviatoric part of the nearly incompressible neo-Hookean
c input: mu, lame constant mu
c     detJ, det(F) = J
c     bb, left cauchy-green tensor = F*F^T
c output: sigdev, deviatoric cauchy stress sigma' = mu*J^(-5/3)(b-1/3 Ib I)
c     c_hat, deviatoric spatial elasticity tensor

      subroutine nh_dev(mu, detJ, bb, sigdev, c_hat, INFO)
      implicit none

      integer INFO, i, j, k, l
      real*8 mu, detJ, bb(3,3)
      real*8 sigdev(3,3), c_hat(3,3,3,3)
      real*8 J23i, kap, bbar(3,3), trbbar
      real*8 dij, dkl, dik, djl, dil, djk

      INFO = 0
      if (detJ .lt. 1.0d-12) then
         INFO = 1
         return
      endif

c     kap = mu/J
c     distortional left cauchy-green bbar = J^(-2/3)*b
      kap  = mu / detJ
      J23i = detJ**(-2.0d0/3.0d0)

      trbbar = 0.0d0
      do i = 1, 3
         do j = 1, 3
            bbar(i,j) = J23i*bb(i,j)
         enddo
         trbbar = trbbar + bbar(i,i)
      enddo

c     sigma' = kap*(bbar - (1/3)*tr(bbar)*I)
      do i = 1, 3
         do j = 1, 3

            dij = 0.0d0
            if (i .eq. j) dij = 1.0d0

            sigdev(i,j) = kap*(bbar(i,j) - (1.0d0/3.0d0)*trbbar*dij)

         enddo
      enddo

c     deviatoric spatial elasticity tensor c_hat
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

                  c_hat(i,j,k,l) =
     >               -(2.0d0/3.0d0)*kap*(bbar(i,j)*dkl+dij*bbar(k,l))
     >               +(2.0d0/9.0d0)*kap*trbbar*dij*dkl
     >               +(1.0d0/3.0d0)*kap*trbbar*(dik*djl+dil*djk)

               enddo
            enddo
         enddo
      enddo

      return
      end