c23456789012345678901234567890123456789012345678901234567890123456789012
c fkrplk is a new version of the Russ H, Ed L, cpuhog program, at      c
c present (7-feb-1997), the only difference between this and the       c
c original version is that temporary arrays are used for Phi in the    c
c *up routines, this speeds things up by about 20%.                    c
c jmm, 7-feb-1997                                                      c
c Reference: Hamilton, Lu and Petrosian, Apj 354, 726 (1990)           c
c                                                                      c
c Changes by Leon Ofman:                                               c
c 3-1-2001 /univ/ and /univ1/ were moved to fkrplk.h                   c
c                                                                      c
c Changes (2026): run parameters read from the namelist file           c
c fkrplk.nml; additive loop-top source, with the 2021 code path      c
c kept as legacy=.true.; particle ledger written to budfile.          c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      program fkrplk
c
c  This is it!!
c
      include 'fkrplk.h'
      common /ctau/ dtau(ntaumax), rlmbda2(ntaumax)
      common /bmag/ bm(0:ntaumax)
      common /ce/ de(nemax), beta2(0:nemax), e(-1:nemax+1)
      common /cmu/ dmu(-nmumax+1:nmumax), onmu2(-nmumax:nmumax),
     +     onmu22(-nmumax+1:nmumax), rb3g2(0:nemax), bconv(0:ntaumax)

      parameter(ntrmax=999)
      real soft(0:ntaumax), tau(0:ntaumax)
      real tr(0:ntrmax)
      logical symloop, impulsive, exists
      character*128 outfile, budfile
      double precision bstart

      namelist /run/ emin, emax, taumax, ned, nmud, ntaud, ntr, tr,
     +     newr, legacy, symloop, impulsive, outfile, budfile, nbud,
     +     rho0, xc, b0, rm, delta

      data (tr(i),i=0,99)
     +     /0.00,0.11,0.21,  0.32,  0.42,  0.53,  0.64,  0.74,  0.85,
     +     0.96,  1.06,  1.17,  1.27,  1.38,  1.49,  1.59,  1.70,  1.80,
     +     1.91,  2.02,  2.12,  2.23,  2.33,  2.44,  2.55,  2.65,  2.76,
     +     2.87,  2.97,  3.08,  3.18,  3.29,  3.40,  3.50,  3.61,  3.71,
     +     3.82,  3.93,  4.03,  4.14,  4.25,  4.35,  4.46,  4.56,  4.67,
     +     4.78,  4.88,  4.99,  5.09,  5.20,  5.31,  5.41,  5.52,  5.62,
     +     5.73,  5.84,  5.94,  6.05,  6.16,  6.26,  6.37,  6.47,  6.58,
     +     6.69,  6.79,  6.90,  7.00,  7.11,  7.22,  7.32,  7.43,  7.54,
     +     7.64,  7.75,  7.85,  7.96,  8.07,  8.17,  8.28,  8.38,  8.49,
     +     8.60,  8.70,  8.81,  8.92,  9.02,  9.13,  9.23,  9.34,  9.45,
     +     9.55,  9.66,  9.76,  9.87,  9.98, 10.08, 10.19, 10.29, 10.40,
     +     10.51/
c
c  Defaults reproduce Configuration 2 (10 keV - 10 MeV) with the
c  corrected source; every value can be overridden in fkrplk.nml.
c
      emin = 10.
      emax = 10000.
      taumax = 2.e-3
      ned = 120
      nmud = 60
      ntaud = 120
      ntr = 99
      newr = 120
      legacy = .false.
      symloop = .true.
      impulsive = .false.
      outfile = 'fkrplk.out'
      budfile = 'fkrplk.budget'
      nbud = 100
      ntauwr = 1

      inquire(file='fkrplk.nml', exist=exists)
      if(exists)then
         open(unit=11, file='fkrplk.nml', status='old')
         read(11, nml=run)
         close(11)
      endif
c
c  Validate the reporting schedule: the 2021 conf4 run used ntr=120
c  with tr(0:99) and silently read garbage for tmax.
c
      if(ntr .lt. 0 .or. ntr .gt. ntrmax)then
         print*,'ERROR: ntr must be in 0..',ntrmax
         stop 1
      endif
      do 5 i=1,ntr
         if(tr(i) .le. tr(i-1))then
            print*,'ERROR: tr must increase strictly; check tr(',i,')'
            stop 1
         endif
 5    continue
c
c  taumax must be the column depth of the half loop, 20*rho0*xc/1e24,
c  or B at the footpoint is not rm*b0.
c
      taul = 20.*rho0*xc/1.e24
      if(abs(taumax/taul - 1.) .gt. 1.e-3)then
         print*,'ERROR: taumax =',taumax,' but 20*rho0*xc/1e24 =',taul
         stop 1
      endif
      tmax = tr(ntr)
      itr = 0

      open(unit=10,file=outfile)
      open(unit=12,file=budfile)
c
c  Intialize the arrays ...
c
      call init(rhomax,soft,tau)
      if(newr .gt. ne) newr = ne
      do 6 ib=0,1
         do 6 m=0,ntau
            do 6 l=-nmu,nmu
               do 6 k=0,ne
                  phi(k,l,m,ib) = 0.
 6    continue
c
c  Convert dimensionless time "y" to real time "t".
c  Assuming that ln(Lambda) = 20 and fully ionized hydrogen.
c
      ytot = 1.6666667e12/rhomax
      ttoy = 1./ytot
      dt = ytot*dy
      t = 0.0
      i = 0
c
 202  format(1p6e14.5e3)
 204  format(15i5)
      write(10,202) dt, tmax, dy, rhomax
      write(10,204) newr,nmu,ntau/ntauwr,ntr
      write(10,202) (511.*e(k), k=0,newr)
      write(10,202) (amu(l), l=-nmu,nmu)
      write(10,202) (dtau(m), m=ntauwr,ntau,ntauwr)
      write(10,202) (tau(m), m=ntauwr,ntau,ntauwr)
      write(10,202) (soft(m), m=ntauwr,ntau,ntauwr)
      write(10,202) (bm(m), m=0,ntau,ntauwr)

      write(12,'(a)') '# t[s] N injected lost_footpoint lost_Emin'//
     +     ' err_mirror err_pitch phi_min n_negative legacy'
 206  format(1p8e15.6e3, i10, l3)
c
c  Step forward in time and compute the solution.
c
      bnow = 0.d0
      binj = 0.d0
      btau = 0.d0
      beng = 0.d0
      bmir = 0.d0
      bmu  = 0.d0
      ii = 1
      jj = 0
 1    continue
         if(impulsive .and. i .gt. 0)goto 4
         bstart = bnow
         call inject(ii,jj,t)
         call count(jj, bnow)
         binj = binj + (bnow - bstart)
 4       i = i+1
         t = i*dt
c
c  Check to see if we need a report.  If time step
c  steps over the report time readjust the time step.
c
         if(t .ge. tr(itr))then
            dtnew = tr(itr) - (i-1)*dt
            dyold = dy
            dy = ttoy*dtnew
            call fpstep(ii, jj, symloop)
            call check(jj, tr(itr), phimin, nneg)
            write(12,206) tr(itr), bnow, binj, btau, beng, bmir, bmu,
     +           phimin, nneg, legacy
            write(10,*) tr(itr), i
            do 2 m=0,ntau,ntauwr
               do 3 l=-nmu,nmu
                  write(10,202) (phi(k,l,m,jj), k=0,newr)
 3             continue
 2          continue
            dtnew = i*dt - tr(itr)
            dy = ttoy*dtnew
            call fpstep(ii, jj, symloop)
            itr = itr + 1
            dy = dyold
         else
            call fpstep(ii, jj, symloop)
            if(mod(i, nbud) .eq. 0)then
               call check(jj, t, phimin, nneg)
               write(12,206) t, bnow, binj, btau, beng, bmir, bmu,
     +              phimin, nneg, legacy
            endif
         endif
      if(t .lt. tmax)goto 1
      close(unit=10)
      close(unit=12)
      end
