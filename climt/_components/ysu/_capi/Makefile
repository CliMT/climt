FC=gfortran
FFLAGS=-O2 -ffree-line-length-none -fdefault-real-8 -fdefault-double-8

ysu_driver: machine.o ysu_dump.o ysuvdif_instr.o ysu_driver.o
	$(FC) $(FFLAGS) $^ -o $@

%.o: %.F90
	$(FC) $(FFLAGS) -c $< -o $@

%.o: %.F
	$(FC) $(FFLAGS) -c $< -o $@

machine.o: machine.F
ysu_dump.o: ysu_dump.F90 machine.o
ysuvdif_instr.o: ysuvdif_instr.F90 machine.o ysu_dump.o
ysu_driver.o: ysu_driver.F90 machine.o ysu_dump.o ysuvdif_instr.o

clean:
	rm -f *.o *.mod ysu_driver
