include ../../config/Makefile.local

NIFTI_CFLAGS ?= -I/usr/include/nifti
NIFTI_LIBS ?= -lnifti2 -lznz -lz
SAM_ENABLE_NIFTIPEAK_C ?= 0

.PHONY: all native clean

all:
	mkdir -p "$(BDIR)"
	printf '%s\n' '#!/bin/sh' 'export PYTHONPATH="$(SRCDIR)/src$${PYTHONPATH:+:$$PYTHONPATH}"' 'exec python3 -m samsrc.niftipeak "$$@"' > "$(BDIR)/NIFTIPeak"
	chmod +x "$(BDIR)/NIFTIPeak"

ifeq ($(SAM_ENABLE_NIFTIPEAK_C),1)
all: native
endif

native: NIFTIPeak-c
	mkdir -p "$(BDIR)"
	cp $< "$(BDIR)/NIFTIPeak-c"

NIFTIPeak-c: NIFTIPeak.c $(wildcard $(SRCDIR)/include/*.h) $(LIBDIR)/libsam.$(LIBEXT) $(LIBDIR)/libsamutil.$(LIBEXT)
	$(CC) $(NIFTI_CFLAGS) $(CFLAGS) $< -o $@ $(LDFLAGS) $(NIFTI_LIBS) -lm

clean:
	rm -f NIFTIPeak-c "$(BDIR)/NIFTIPeak" "$(BDIR)/NIFTIPeak-c"
