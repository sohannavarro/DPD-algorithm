FC = gfortran
FCFLAGS = -O3 -Wall -Wextra -fbacktrace -fcheck=all #-ffpe-trap=underflow,denormal -g
FLFLAGS =

OBJ = r1279/r1279.f90 r1279/ran2.f

all: dpd_dynamics stats

dpd_dynamics: dpd_dynamics.f90
	$(FC) $(FCFLAGS) -o $@ $(OBJ) $<

stats: stats.f90
	$(FC) $(FCFLAGS) -o $@ $(OBJ) $<

#dpd_dynamics_set_conf: dpd_dynamics_set_conf.f
#	$(FC) $(FCFLAGS) -o $@ $(OBJ) $<

#binning: binning.f90
#	$(FC) $(FCFLAGS) -o $@ $<

#jackknife: jackknife.f90
#	$(FC) $(FCFLAGS) -o $@ $<

clean:
	rm dpd_dynamics *.mod *.out

fullclean:
	rm dpd_dynamics *.mod *.out
	rm img/*
