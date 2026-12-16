      subroutine inject(in,out,t)
c
c  Electron source: power law in energy, (e0/E)**delta, isotropic in
c  pitch angle, at the loop top, with a triangular time profile ft0(t)
c  rising from 0.1 at t=0 to 1 at t=1 s and reaching 0 at t=2.11 s.
c
c  legacy = .false. (corrected): the source is added as a rate.
c  In one step the half loop receives dy*g(E)*ft0(t) electrons per unit E and mu,
c  deposited in the loop-top cell of width dtau/2.  Electrons already
c  at tau = 0 are kept, so the symmetric loop top is transparent.
c
c  legacy = .true. (as in the 2021 thesis runs): phi at tau = 0 is
c  overwritten with g(E)*ft0(t) for every mu, after a Gaussian initial
c  condition at t = 0.  This pins the loop top to the source value and
c  turns it into an absorber once ft0 = 0.
c
      include 'fkrplk.h'
      common /ctau/ dtau(ntaumax), rlmbda2(ntaumax)
      integer out, in
c
      delta = 5.
      e0 = 10./511.
      sa = 5.0e-2
c
      if(t .le. 1.0) then
         ft0 = 0.1+0.9*t
      else
         ft0 = 1.9-0.9*t
      endif
      if(ft0 .le. 0) ft0 = 0.0
c
      if(.not. legacy)then
         if(ft0 .le. 0.) return
         rate = dy*ft0/(0.5*dtau(1))
         do k=0,ne
            e = 1./sqrt(1.-beta(k)**2)-1.
            g = (e0/e)**delta
            do l=-nmu,nmu
               phi(k,l,0,out) = phi(k,l,0,out) + rate*g
            enddo
         enddo
         return
      endif
c
      if(t .le. 0.)then
         do k=0,ne
            do m=0,ntau
               do l=-nmu,nmu
                 e = 1./sqrt(1.-beta(k)**2)-1.
                 g = (e0/e)**delta
                 s = real(m)/real(ntau)
                 f = exp(-(s/sa)**2)
                 phi(k,l,m,out) = g*f*ft0
               enddo
            enddo
         enddo
      else
         do k=0,ne
            do l=-nmu,nmu
               e = 1./sqrt(1.-beta(k)**2)-1.
               g = (e0/e)**delta
               phi(k,l,0,out) = g*ft0
            enddo
         enddo
      endif
      return
      end
