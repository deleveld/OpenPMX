########################################################################
#
# This file is part of OpenPMX (https://github.com/deleveld/openpmx).
# Copyright (c) 2024 Douglas Eleveld.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 3.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <http://www.gnu.org/licenses/>.
#
# Incremental replacement for the "install" script. Usage:
#
#   make [pthread|openmp|singlethread] [server|notserver]
#   make clean
#
# or equivalently  make TARGET=openmp SERVER=server
#
# Objects are only rebuilt when their source, a header they include
# (tracked with -MMD) or the build configuration (target, server,
# platform, compiler, flags) changes. Run "make" from the OpenPMX
# directory.

.DELETE_ON_ERROR:
.DEFAULT_GOAL := all

########################################################################
# command line arguments, same words as the install script

TARGET ?= pthread
SERVER ?= notserver

TARGET_GOAL := $(lastword $(filter pthread openmp singlethread,$(MAKECMDGOALS)))
ifneq ($(TARGET_GOAL),)
TARGET := $(TARGET_GOAL)
endif
SERVER_GOAL := $(lastword $(filter server notserver,$(MAKECMDGOALS)))
ifneq ($(SERVER_GOAL),)
SERVER := $(SERVER_GOAL)
endif

ifneq ($(MAKECMDGOALS),clean)
ifeq ($(filter pthread openmp singlethread,$(TARGET)),)
$(error target "$(TARGET)" not recognized)
endif
ifeq ($(filter server notserver,$(SERVER)),)
$(error server "$(SERVER)" not recognized)
endif
endif

########################################################################
# platform and path

ifeq ($(origin PLATFORM),undefined)
UNAME_S := $(shell uname -s 2>/dev/null)
PLATFORM := unknown
ifneq ($(filter Darwin,$(UNAME_S)),)
PLATFORM := macos
endif
ifneq ($(filter Linux,$(UNAME_S)),)
PLATFORM := linux
endif
ifneq ($(filter MINGW% MSYS% CYGWIN%,$(UNAME_S)),)
PLATFORM := msys2
endif
ifeq ($(PLATFORM),unknown)
ifneq ($(shell grep -i microsoft /proc/version 2>/dev/null),)
PLATFORM := wsl
endif
endif
endif

OPENPMXPATH := $(realpath $(patsubst %/,%,$(dir $(lastword $(MAKEFILE_LIST)))))
ifneq ($(realpath $(CURDIR)),$(OPENPMXPATH))
$(error run make from the OpenPMX directory ($(OPENPMXPATH)) or use make -C)
endif

$(info install $(TARGET) $(SERVER) $(PLATFORM))
$(info path $(OPENPMXPATH))

########################################################################
# general build flags

ifeq ($(origin CC),default)
CC := gcc
endif
LIBNAME := openpmx
CFLAGS := -g -O2 -W -Wall -Wextra -march=native -mtune=native
CLIBFLAGS := -Wfloat-conversion -Wformat -Werror=format-security -Wno-override-init -Wwrite-strings -Isrc
LFLAGS :=

# adjust flags for different platforms
ifeq ($(PLATFORM),macos)
CLIBFLAGS += -fPIC
ifeq ($(shell uname -m),arm64)
CFLAGS += -mcpu=apple-m1
else
CFLAGS += -march=native
endif
LFLAGS += -flto
else ifeq ($(PLATFORM),linux)
CLIBFLAGS += -fPIC
LFLAGS += -flto
else ifeq ($(PLATFORM),wsl)
CLIBFLAGS += -fPIC
LFLAGS += -flto
else ifeq ($(PLATFORM),msys2)
CFLAGS += -I/mingw64/include
LFLAGS += -L$(OPENPMXPATH)/lib -L/mingw64/lib
LFLAGS += -flto
else ifneq ($(MAKECMDGOALS),clean)
$(error platform $(PLATFORM) not recognized)
endif

# handle different flags for targets
ifeq ($(TARGET),openmp)
CFLAGS += -fopenmp
LFLAGS += -fopenmp -lgomp
PARALLEL_DEFINE := OPENPMX_PARALLEL_OPENMP
endif
ifeq ($(TARGET),pthread)
CFLAGS += -pthread
LFLAGS += -pthread
PARALLEL_DEFINE := OPENPMX_PARALLEL_PTHREADS
endif
ifeq ($(TARGET),singlethread)
PARALLEL_DEFINE := OPENPMX_PARALLEL_SINGLETHREAD
endif

# for server the queue is in the install dir so only a single instance
# can run per install.
ifeq ($(SERVER),server)
SERVER_DEFINE := OPENPMX_SERVER
else
SERVER_DEFINE := OPENPMX_NOTSERVER
endif

########################################################################
# sources

SOURCEFILES := pmxstate.c options.c ievaluate.c predict.c stage1.c \
	checkout.c popmodel.c encode.c nonzero.c omegainfo.c \
	linalg.c print.c idata.c table.c scatter.c estimate.c \
	simulate.c reload.c server_queue.c \
	profile.c covariance.c vpc.c npde.c \
	dataconfig/dataconfig.c \
	advan/advan.c advan/pred.c \
	advan/onecomp.c advan/onecomp_depot.c \
	advan/twocomp.c advan/threecomp.c \
	advan/diffeqn_test.c advan/diffeqn_libgsl.c \
	advan/eigen.c advan/tci.c \
	models/propofol_eleveld.c \
	models/propofol_schnider.c \
	models/remifentanil_eleveld.c \
	models/remifentanil_minto.c \
	models/sufentanil_gepts.c \
	models/remimazolam_eleveld.c \
	utils/vector.c utils/various.c \
	utils/getdelim.c utils/errctx.c utils/filecontent.c \
	bobyqa/bobyqa.c

# objects are flat in build/ named after the basename, like the install script
OBJECTFILES := $(addprefix build/,$(notdir $(SOURCEFILES:.c=.o)))
DEPFILES := $(OBJECTFILES:.o=.d) build/openpmxtran.d

vpath %.c $(sort $(dir $(addprefix src/,$(SOURCEFILES))))

LIBRARY := lib/lib$(LIBNAME).a
BUILDFLAGS := src/buildflags.h
STAMP := build/config.stamp

########################################################################
# targets

.PHONY: all clean FORCE pthread openmp singlethread server notserver
all: bin/openpmxtran $(LIBRARY) openpmx
	@printf 'openpmx install success\n'

# selecting a configuration on the command line just builds all
pthread openmp singlethread server notserver: all
	@:

build bin lib:
	@mkdir -p $@

# Everything that affects the compiled result is written into a stamp
# file which is only touched when it changes. Objects depend on
# buildflags.h which depends on the stamp, so a configuration change
# rebuilds everything and nothing else does.
export OPENPMX_CONFIG := $(TARGET) $(SERVER) $(PLATFORM) $(OPENPMXPATH) CC=$(CC) CFLAGS=$(CFLAGS) CLIBFLAGS=$(CLIBFLAGS) LFLAGS=$(LFLAGS)

$(STAMP): FORCE | build
	@printf '%s\n' "$$OPENPMX_CONFIG" | cmp -s - $@ || printf '%s\n' "$$OPENPMX_CONFIG" > $@

$(BUILDFLAGS): $(STAMP)
	@{ printf '#define OPENPMX_INSTALL_PLATFORM_%s\n' '$(PLATFORM)'; \
	   printf '#define OPENPMX_INSTALL_PLATFORM_NAME "%s"\n' '$(PLATFORM)'; \
	   printf '#define OPENPMX_INSTALL_PATH "%s"\n' '$(OPENPMXPATH)'; \
	   printf '#define %s\n' '$(PARALLEL_DEFINE)'; \
	   printf '#define %s\n' '$(SERVER_DEFINE)'; \
	 } > $@

# compile openpmxtran
bin/openpmxtran: src/openpmxtran.c $(BUILDFLAGS) | bin build
	@printf 'compile openpmxtran\n'
	@$(CC) $(CFLAGS) -MMD -MP -MF build/openpmxtran.d -MT $@ src/openpmxtran.c -o $@ $(LFLAGS) -lm

# compile source code to object files
build/%.o: %.c $(BUILDFLAGS) | build
	@printf 'compile %s\n' '$(patsubst src/%,%,$<)'
	@$(CC) $(CFLAGS) $(CLIBFLAGS) -Iinclude -MMD -MP -c $< -o $@

# build library from object files
$(LIBRARY): $(OBJECTFILES) | lib
	@printf 'build library\n'
	@rm -f $@
	@ar rcs $@ $(OBJECTFILES)

# write the openpmx script from the template
openpmx: $(STAMP) src/_openpmx_template
	@printf 'write openpmx script\n'
	@{ printf '#!/bin/bash\n'; \
	   printf 'set -euo pipefail\n'; \
	   printf '########################################################################\n'; \
	   printf '# OpenPMX build options\n'; \
	   printf 'CC=%s\n' '$(CC)'; \
	   printf 'CFLAGS="%s"\n' '$(CFLAGS)'; \
	   printf 'LFLAGS="%s"\n' '$(LFLAGS)'; \
	   printf 'OPENPMXPATH="%s"\n' '$(OPENPMXPATH)'; \
	   printf 'PLATFORM="%s"\n' '$(PLATFORM)'; \
	   cat src/_openpmx_template; \
	 } > $@
	@chmod a+x $@

clean:
	rm -vf build/*.o build/*.d build/config.stamp
	rm -vf bin/openpmxtran
	rm -vf lib/*.a
	rm -vf openpmx
	rm -vf $(BUILDFLAGS)
	@printf 'openpmx install clean success\n'

-include $(DEPFILES)
