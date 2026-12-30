# Build the YSU boundary-layer library (see README).

YSU_FLAGS = -O2 -ffree-line-length-none -fdefault-real-8 -fdefault-double-8 -fPIC

ifeq ($(origin FC),default)
FC = gfortran
endif

OBJS = machine.o ysuvdif.o ysu_binder.o

all: lib_ysu

lib_ysu: libysu.a

libysu.a: $(OBJS)
	ar rcs libysu.a $(OBJS)

# YSU_FLAGS come last: their -O2 wins over the one in FFLAGS.
machine.o: machine.F
	$(FC) $(FFLAGS) $(YSU_FLAGS) -c $< -o $@

ysuvdif.o: ysuvdif.F90 machine.o
	$(FC) $(FFLAGS) $(YSU_FLAGS) -c $< -o $@

ysu_binder.o: ysu_binder.f90 ysuvdif.o
	$(FC) $(FFLAGS) $(YSU_FLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) *.mod libysu.a
