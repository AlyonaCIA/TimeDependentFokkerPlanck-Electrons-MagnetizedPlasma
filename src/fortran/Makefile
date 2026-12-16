# =============================================================================
# Makefile for the Time-Dependent Fokker-Planck Solver (fkrplk)
#
# fkrplk.x     double precision (default REAL promoted to 8 bytes).
# fkrplk_sp.x  single precision, as in the 2021 thesis runs; use it with
#              legacy = .true. to reproduce experiments/conf_original/fkrplk.test.
# Run parameters are read from ./fkrplk.nml (see ../../runs/*/fkrplk.nml).
# =============================================================================

FC       = gfortran
FFLAGS   = -ffixed-line-length-80 -O3
DPFLAGS  = -fdefault-real-8 -fdefault-double-8
HEADER   = fkrplk.h

SOURCES  = main.f init.f inject.f bfield.f dands.f cntridag.f \
           tauup.f bcup.f eup.f muup.f budget.f

all: fkrplk.x fkrplk_sp.x

fkrplk.x: $(SOURCES) $(HEADER)
	$(FC) $(FFLAGS) $(DPFLAGS) -o $@ $(SOURCES)

fkrplk_sp.x: $(SOURCES) $(HEADER)
	$(FC) $(FFLAGS) -o $@ $(SOURCES)

clean:
	rm -f *.o fkrplk.x fkrplk_sp.x

.PHONY: all clean

# --- Regression tests against HLP90 analytic solutions ---
TESTSRC  = ../../tests/fortran/test_hlp90.f init.f bfield.f dands.f \
           cntridag.f tauup.f bcup.f eup.f muup.f budget.f

test: $(TESTSRC) $(HEADER)
	$(FC) $(FFLAGS) $(DPFLAGS) -I. -o test_hlp90.x $(TESTSRC)
	./test_hlp90.x

.PHONY: test
