      program test_hlp90
c
c  Regression tests of the single operators against the analytic
c  solutions used by Hamilton, Lu & Petrosian (1990, ApJ 354, 726):
c    muup : pitch-angle diffusion, Legendre expansion (their eq. 16)
c    bcup : magnetic mirroring, tanh solution (their eq. 13)
c    eup  : Coulomb energy loss, characteristics (their eq. 12)
c  Each test prints its maximum relative error and the program stops
c  with status 1 if any error exceeds its tolerance.
c
      include 'fkrplk.h'
      common /ctau/ dtau(ntaumax), rlmbda2(ntaumax)
      common /ce/ de(nemax), beta2(0:nemax), e(-1:nemax+1)
      common /cmu/ dmu(-nmumax+1:nmumax), onmu2(-nmumax:nmumax),
     +     onmu22(-nmumax+1:nmumax), rb3g2(0:nemax), bconv(0:ntaumax)
      real soft(0:ntaumax), tau(0:ntaumax)
      logical ok
      double precision errmu, errmir, erren, erralt

      emin = 10.
      emax = 1000.
      taumax = 2.e-3
      ned = 120
      nmud = 60
      ntaud = 4
      legacy = .false.
      call init(rhomax, soft, tau)

      call tmuup(errmu)
      call tmirror(errmir)
      call tenergy(erren, erralt)

      ok = .true.
      print '(a,1pe10.3,a)', ' muup  (HLP90 eq.16) max rel err ',
     +     errmu, '  tol 2.0e-02'
      if(errmu .gt. 2.d-2) ok = .false.
      print '(a,1pe10.3,a)', ' bcup  (HLP90 eq.13) max rel err ',
     +     errmir, '  tol 2.0e-02'
      if(errmir .gt. 2.d-2) ok = .false.
      print '(a,1pe10.3,a)', ' eup   (HLP90 eq.12) E>=3 emin    ',
     +     erren, '  tol 2.0e-02'
      if(erren .gt. 2.d-2) ok = .false.
c     Boundary layer at emin: the first step is emin/4 for any ne
c     (init.f), so this error does not shrink with ne; it scales as
c     (emin/4)**1.3 (3.6%, 1.4%, 0.6% for emin/4, /8, /16).
      print '(a,1pe10.3,a)', ' eup   (HLP90 eq.12) all E        ',
     +     erralt, '  tol 4.0e-02'
      if(erralt .gt. 4.d-2) ok = .false.
      if(.not. ok)then
         print*,'FAIL'
         stop 1
      endif
      print*,'PASS'
      end


      double precision function p2(x)
      double precision x
      p2 = 0.5d0*(3.d0*x*x - 1.d0)
      return
      end

      double precision function p4(x)
      double precision x
      p4 = (35.d0*x**4 - 30.d0*x*x + 3.d0)/8.d0
      return
      end


      subroutine tmuup(err)
c
c  f0 = 2 mu**4 - mu**2 + 1/8 = a0 + a2 P2 + a4 P4 decays as
c  a_l P_l exp(-l(l+1) b4 y) with b4 = 1/(beta**3 gamma**2).
c  Error is measured at b4*y = 0.05 and 0.25, relative to max |f|.
c
      include 'fkrplk.h'
      common /cmu/ dmu(-nmumax+1:nmumax), onmu2(-nmumax:nmumax),
     +     onmu22(-nmumax+1:nmumax), rb3g2(0:nemax), bconv(0:ntaumax)
      double precision err, a0, a2, a4, x, fa, b4, y, yend, p2, p4
      double precision fmax, dyd
      external p2, p4
      call fitleg(a0, a2, a4)
      do 1 k=0,ne
         do 1 l=-nmu,nmu
            x = amu(l)
            phi(k,l,0,0) = 2.d0*x**4 - x*x + 0.125d0
 1    continue
      rlmbda(0) = 1.
      k = ne/2
      b4 = rb3g2(k)
      err = 0.d0
      y = 0.d0
      dyd = 2.d-3/b4
      dy = dyd
      do 5 ip=1,2
         if(ip .eq. 1) yend = 0.05d0/b4
         if(ip .eq. 2) yend = 0.25d0/b4
 2       if(y + 0.5d0*dyd .lt. yend)then
            call muup(0,1)
            do 3 kk=0,ne
               do 3 l=-nmu,nmu
                  phi(kk,l,0,0) = phi(kk,l,0,1)
 3          continue
            y = y + dyd
            goto 2
         endif
         fmax = 0.d0
         do 4 l=-nmu,nmu
            x = amu(l)
            fa = a0 + a2*p2(x)*exp(-6.d0*b4*y)
     +           + a4*p4(x)*exp(-20.d0*b4*y)
            fmax = max(fmax, abs(fa))
 4       continue
         do 6 l=-nmu,nmu
            x = amu(l)
            fa = a0 + a2*p2(x)*exp(-6.d0*b4*y)
     +           + a4*p4(x)*exp(-20.d0*b4*y)
            err = max(err, abs(phi(k,l,0,0) - fa)/fmax)
 6       continue
 5    continue
      return
      end


      subroutine fitleg(a0, a2, a4)
c
c  Exact Legendre coefficients of 2 mu**4 - mu**2 + 1/8:
c  mu**2 = (1 + 2 P2)/3, mu**4 = (7 + 20 P2 + 8 P4)/35.
c
      double precision a0, a2, a4
      a0 = 2.d0*7.d0/35.d0 - 1.d0/3.d0 + 0.125d0
      a2 = 2.d0*20.d0/35.d0 - 2.d0/3.d0
      a4 = 2.d0*8.d0/35.d0
      return
      end


      subroutine tmirror(err)
c
c  d phi/dy = d/dmu [ (1-mu**2)/2 * kap * phi ], kap = beta*bconv.
c  phi(mu,y) = (1-T**2)/(1+mu T)**2 * f0((mu+T)/(1+mu T)),
c  T = tanh(kap*y/2), for an isotropic f0 = 1 (HLP90 eq. 13).
c  Error measured at kap*y = 0.5, relative to the local value.
c
      include 'fkrplk.h'
      common /cmu/ dmu(-nmumax+1:nmumax), onmu2(-nmumax:nmumax),
     +     onmu22(-nmumax+1:nmumax), rb3g2(0:nemax), bconv(0:ntaumax)
      double precision err, kap, y, yend, tt, x, fa, dyd
      do 1 m=0,ntau
         bconv(m) = 1.
 1    continue
      do 2 k=0,ne
         do 2 l=-nmu,nmu
            phi(k,l,0,0) = 1.d0
 2    continue
      k = ne
      kap = beta(k)*bconv(0)
      dyd = 0.25d0*dmu(nmu)/kap
      dy = dyd
      y = 0.d0
      yend = 0.5d0/kap
 3    if(y + 0.5d0*dyd .lt. yend)then
         call bcup(0,1)
         do 4 kk=0,ne
            do 4 l=-nmu,nmu
               phi(kk,l,0,0) = phi(kk,l,0,1)
 4       continue
         y = y + dyd
         goto 3
      endif
      tt = tanh(0.5d0*kap*y)
      err = 0.d0
      do 5 l=-nmu,nmu
         x = amu(l)
         fa = (1.d0 - tt*tt)/(1.d0 + x*tt)**2
         err = max(err, abs(phi(k,l,0,0) - fa)/fa)
 5    continue
      return
      end


      subroutine tenergy(err, errall)
c
c  d phi/dy = d/dE (phi/beta) with phi0 = (e(0)/E)**3.  Along
c  characteristics eta(E_in) = eta(E) + y, eta = sqrt(g**2-1)+asin(1/g),
c  and phi = beta(E)/beta(E_in) * phi0(E_in) (HLP90 eq. 12).  Only
c  energies with E_in < emax are compared (no inflow from above).
c
      include 'fkrplk.h'
      common /ce/ de(nemax), beta2(0:nemax), e(-1:nemax+1)
      double precision err, errall, y, yend, g, eta, ein, gin, bin
      double precision fa, dyd
      double precision lo, hi, emaxd, eta0
      do 1 m=0,ntau
         rlmbda(m) = 1.
 1    continue
      do 2 k=0,ne
         do 2 l=-nmu,nmu
            phi(k,l,0,0) = (e(0)/e(k))**3
 2    continue
c     half the energy Courant limit beta(0)*de(1) used in init
      dyd = 0.5d0*beta(0)*de(1)
      dy = dyd
      y = 0.d0
      yend = 0.05d0
 3    if(y + 0.5d0*dyd .lt. yend)then
         call eup(0,1)
         do 4 k=0,ne
            do 4 l=-nmu,nmu
               phi(k,l,0,0) = phi(k,l,0,1)
 4       continue
         y = y + dyd
         goto 3
      endif
      emaxd = e(ne)
      err = 0.d0
      errall = 0.d0
      do 6 k=0,ne
         g = e(k) + 1.d0
         eta0 = sqrt(g*g - 1.d0) + asin(1.d0/g) + y
c        invert eta(gin) = eta0 by bisection on E_in
         lo = e(k)
         hi = 10.d0*emaxd + 10.d0
         do 5 it=1,200
            ein = 0.5d0*(lo+hi)
            gin = ein + 1.d0
            eta = sqrt(gin*gin - 1.d0) + asin(1.d0/gin)
            if(eta .lt. eta0)then
               lo = ein
            else
               hi = ein
            endif
 5       continue
         if(ein .gt. 0.8d0*emaxd) goto 6
         gin = ein + 1.d0
         bin = sqrt(1.d0 - 1.d0/(gin*gin))
         fa = beta(k)/bin*(e(0)/ein)**3
         errall = max(errall, abs(phi(k,0,0,0) - fa)/fa)
         if(e(k) .ge. 3.d0*e(0))
     +        err = max(err, abs(phi(k,0,0,0) - fa)/fa)
 6    continue
      return
      end
