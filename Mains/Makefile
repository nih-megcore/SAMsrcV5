include ../config/Makefile.local

sprogs = SAMcov SAMwts SAM3d SAM4d SAMers SAMepi SAMpower SAMsimulate OPMsim #PatchWts SAM3dc ROIwts SAM4dc

mprogs = orthohull NIFTIPeak

scripts = 3dNormalize FSnormals ROIbuilder

all clean:
	# Use generic Makefile.prog for simple progs
	for x in $(sprogs) ; do \
		env PROG=$$x $(MAKE) -C $$x $@ -f ../Makefile.prog || exit ; \
	done
	# Use Makefile in prog dir
	for x in $(mprogs) $(scripts) ; do \
		env PROG=$$x $(MAKE) -C $$x $@ || exit ; \
	done
	rm -f *~
