#! /bin/bash

# Makefile to build libraries and executables

# Depedencies
COMPILF = gfortran
PYTHON3 = python3

# Others parameters
PAR = NO
UNIV = NO
ADD_FLAGS =
LIB_FLAGS = -O3 -c
ALG_FLAGS = -O3
DIR = .

# On macOS, force an explicit deployment target to keep gfortran and the
# active Apple SDK aligned, while still allowing users to override it from
# the environment if they need a different minimum macOS version.
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
MACOSX_DEPLOYMENT_TARGET ?= $(shell xcrun --show-sdk-version 2>/dev/null | awk -F. '{print $$1 ".0"}')
ifneq ($(strip $(MACOSX_DEPLOYMENT_TARGET)),)
ADD_FLAGS += -mmacosx-version-min=$(MACOSX_DEPLOYMENT_TARGET)
endif
endif

# Induced directories
# >>> [MOD M071] Repertoire renomme en minuscules
# AVANT : CODE_DIR = $(DIR)/Code
CODE_DIR = $(DIR)/code
# <<< [MOD M071]

LIB_DIR = $(CODE_DIR)/lib
BIN_DIR = $(CODE_DIR)/bin
MCMC_DIR = $(CODE_DIR)/mcmc

MAIN_DIR = $(MCMC_DIR)/main
SUB_DIR = $(MCMC_DIR)/sub

# lib option 
LIB=mcmc
ifeq ($(UNIV),YES)
	LIB := $(LIB)_univ
endif
ifeq ($(PAR),YES)
	LIB_FLAGS+= -fopenmp
	ALG_FLAGS+= -fopenmp
	LIB := $(LIB)_par
endif

# Utilities
mod: 
	test ! -f $(SUB_DIR)/data.mod || rm $(SUB_DIR)/data.mod
	$(COMPILF) $(ADD_FLAGS) -c $(MAIN_DIR)/astrom_mcmco.f -J$(SUB_DIR)
	test ! -f $(MAIN_DIR)/data.mod || rm $(MAIN_DIR)/data.mod
	$(COMPILF) $(ADD_FLAGS) -c $(MAIN_DIR)/astrom_mcmco.f -J$(MAIN_DIR)
# >>> [MOD M001] Le test portait sur $(MAIN_DIR)/data.mod : echec sur un clone neuf
# AVANT : test ! -f $(MAIN_DIR)/data.mod || rm $(DIR)/data.mod
	test ! -f $(DIR)/data.mod || rm $(DIR)/data.mod
# <<< [MOD M001]
	$(COMPILF) $(ADD_FLAGS) -c $(MAIN_DIR)/astrom_mcmco.f -J$(DIR)

library_for:
	test ! -f $(LIB_DIR)/lib$(LIB).a || rm $(LIB_DIR)/lib$(LIB).a
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/utils.f 
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/mcmc.f 
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/mrqfit.f 
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/io.f 
# >>> [MOD G002] Gaia : routines communes aux deux versions
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/gaia.f
# <<< [MOD G002]
# >>> [MOD G018] Parallaxe libre sans Gaia : routines communes
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/plx.f
# <<< [MOD G018]
# >>> [MOD M068] Loi a priori des orbites non liees
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/flyby.f
# <<< [MOD M068]
ifeq ($(UNIV),YES)
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/kepu.f
else
	$(COMPILF) $(LIB_FLAGS) $(ADD_FLAGS) $(SUB_DIR)/kepellip.f
endif	
	ar -rcsv $(LIB_DIR)/lib$(LIB).a *.o
	rm *.o

# >>> [MOD M072] Cible de l'ancienne interface retiree
# AVANT : library_py:
# AVANT : 	$(PYTHON3) -m pip install -r $(DIR)/requirements.txt
# <<< [MOD M072]

# Algorithms avec ou sans _par
# astrom_mcmco:
# 	test ! -f $(BIN_DIR)/$@ || rm $(BIN_DIR)/$@
# 	$(COMPILF) $(ALG_FLAGS) $(ADD_FLAGS) $(MAIN_DIR)/$@.f -L$(LIB_DIR) -l$(LIB) -o $(BIN_DIR)/$@_par

# astrom_mcmco_univ:
# 	test ! -f $(BIN_DIR)/$@ || rm $(BIN_DIR)/$@
# 	$(COMPILF) $(ALG_FLAGS) $(ADD_FLAGS) $(MAIN_DIR)/$@.f -L$(LIB_DIR) -l$(LIB) -o $(BIN_DIR)/$@_par

astrom_%:
ifeq ($(PAR),NO)
	test ! -f $(BIN_DIR)/$@ || rm $(BIN_DIR)/$@
	$(COMPILF) $(ALG_FLAGS) $(ADD_FLAGS) $(MAIN_DIR)/$@.f -L$(LIB_DIR) -l$(LIB) -o $(BIN_DIR)/$@
else
	test ! -f $(BIN_DIR)/$@_par || rm $(BIN_DIR)/$@_par
	$(COMPILF) $(ALG_FLAGS) $(ADD_FLAGS) $(MAIN_DIR)/$@.f -L$(LIB_DIR) -l$(LIB) -o $(BIN_DIR)/$@_par
endif

compile:
	make mod
	make library_for
	make library_for UNIV=YES
	make library_for PAR=YES
	make library_for UNIV=YES PAR=YES
	make astrom_mcmco
	make astrom_mcmco PAR=YES
	make astrom_univ_mcmco UNIV=YES
	make astrom_univ_mcmco UNIV=YES PAR=YES

# >>> [MOD M072] Cible retiree : compile suffit
# AVANT : all: 
# AVANT : 	make compile
# AVANT : 	make library_py
# <<< [MOD M072]
# >>> [MOD M002] Tests de verification, voir tests/README.md
test:
	$(PYTHON3) $(DIR)/tests/run_tests.py

# <<< [MOD M002]
# >>> [MOD M072] Cibles retirees (make compile efface ses .o ; cleanall ne marchait pas)
# AVANT : clean:
# AVANT : 	rm *.o
#
# AVANT : cleanall: 
# AVANT : 	clean
# AVANT : 	rm *.a
# <<< [MOD M072]
