      parameter(nemax=120,nmumax=100,ntaumax=120)
      common /univ/ phi(0:nemax,-nmumax:nmumax,0:ntaumax,0:1)
      common /univ1/ amu(-nmumax:nmumax), ne, nmu, ntau,
     +       beta(0:nemax), rlmbda(0:ntaumax), dy
c
c  Run control, set from the namelist in main (see fkrplk.nml).
c  legacy = .false.: additive loop-top source and donor-cell flux at
c                    the top of the energy grid (corrected code).
c  legacy = .true. : the 2021 code path (overwriting source, centred
c                    flux at emax), kept to reproduce the thesis runs.
c
      logical legacy
      common /ctl/ emin, emax, taumax, ned, nmud, ntaud, legacy
c
c  Plasma, field and source parameters, defaults in block data physdef
c  (bfield.f), overridden by the namelist in main.
c  rho0: density (cm^-3); xc: half-loop length (cm); b0: loop-top field
c  (G); rm: mirror ratio B(xc)/b0; delta: source power-law index.
c
      common /phys/ rho0, xc, b0, rm, delta
c
c  Particle ledger (number in the half loop), accumulated per operator.
c
      double precision bnow, binj, btau, beng, bmir, bmu
      common /bud/ bnow, binj, btau, beng, bmir, bmu
