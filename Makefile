#
# this file holds all machine dependent compiler flags and 
# directories for GMT source code and libraries, most modifications
# should be done in this file or in environment variables such as CC
#

ARCH := $(shell uname -m | awk '{print(tolower($$1))}')
-include machine_dependent.$(ARCH).m

#
GLIB_CFLAGS := $(shell pkg-config --cflags glib-2.0)
GLIB_LIBS   := $(shell pkg-config --libs glib-2.0)


CFLAGS=-Wall $(GLIB_CFLAGS)
FFLAGS=-Wall
#
CFLAGS_OPT = -O2
FFLAGS_OPT = -O2
#
CFLAGS_DEBUG = -g

#
# these are settings for GMT version < 5
#
#GMT_VERSION_OPTION = -DUSE_GMT4
#GMT_INC = -I$(GMT4HOME)/include/ -I$(NETCDFDIR)/include 
#GMT_LIB = -L$(GMT4HOME)/lib -lgmt -lpsl
#
GMTHOME=$(HOME)/progs/src/gmt/build/
GMTHOME_DBG=$(GMTHOME)
#GMTHOME_DBG=$(HOME)/progs/src/gmt/build_dbg/
# these should be defined for newer versions of GMT >= 5

#
GMT_VERSION_OPTION =
GMT_INC = -I$(GMTHOME)/include/gmt/  -I/usr/include/gdal/   # gmt-config --cflags
GMT_LIB = $(GLIB_LIBS) -L$(GMTHOME)/lib/ -lgmt # gmt-config --libes
GMT_LIB_DBG = $(GLIB_LIBS) -L$(GMTHOME_DBG)/lib/ -lgmt # gmt-config --libes
#
# netcdf should work with both
#
#NETCDF_LIB = -L$(NETCDFDIR)/lib/ -lnetcdf
NETCDF_LIB = -L/usr/lib64/mpich/lib/ -lnetcdf



#  makefile for the shansyn package: spherical harmonic analysis
# 
#
#  for license, see COPYRIGHT
#
FORMATS =
# options for the programs
#
OPTIONS = -DBE_VERBOSE

#
SHELL = /bin/sh

#
# object files and libraries
ODIR = objects/$(ARCH)/
# binaries
BDIR = bin/$(ARCH)/
#
#
# LAPACK and BLAS are required (SVD, tridiagonal systems, least squares)
#
MATHLIBS = -llapack -lblas
LAPACK_DEFINE = -DUSE_LAPACK
INCLUDES = -Isrc $(GMT_INC) -I$(NETCDFDIR)/include $(GMT_VERSION_OPTION)
HFILES = src/abconvert.h   src/shana.h src/determine_coeff.h  src/precision.h  src/shsyn.h  src/shansyn.h src/auto_proto.h
#	vectmath.h


#
# spherical hamornic synthesis and analysis
#

SHANA_OBJS =   $(ODIR)/shana.o   $(ODIR)/gauss_legendre.o   $(ODIR)/plgndr.o      \
	$(ODIR)/spline.o $(ODIR)/misc.o 

SHSYN_OBJS =   $(ODIR)/shsyn.o   $(ODIR)/gauss_legendre.o   $(ODIR)/plgndr.o  \
	$(ODIR)/powercorr.o   $(ODIR)/fft.o   $(ODIR)/mygrdio.o $(ODIR)/misc.o \
	$(ODIR)/stats.o



#
# ab model format stuff
#
ABMODEL_OBJ =   $(ODIR)/powercorr.o         $(ODIR)/write_coefficients.o      $(ODIR)/chebyshev.o  \
        $(ODIR)/interpolate_she_model.o   $(ODIR)/read_she_model.o    \
                $(ODIR)/determine_coeff.o   $(ODIR)/splinesc.o                $(ODIR)/splinesf.o \
		$(ODIR)/stats.o  	      $(ODIR)/select_lms.o \
		$(ODIR)/gsh_handling.o
SHSYN_OBJS_DBG=$(SHSYN_OBJS:.o=.dbg.o)
SHANA_OBJS_DBG=$(SHANA_OBJS:.o=.dbg.o)
ABMODEL_OBJS_DBG=$(ABMODEL_OBJS:.o=.dbg.o)

#
# double precision binaries
PROGRAMS = $(BDIR)/shana $(BDIR)/shsyn $(BDIR)/plotlegendre \
	$(BDIR)/abconvert $(BDIR)/cmodellinreg $(BDIR)/calc_pt_corr \
	$(BDIR)/cmodelcorr $(BDIR)/cmodelcorr_gsh  \
	$(BDIR)/abadd $(BDIR)/model2scatter $(BDIR)/cmodelmeancorr \
	$(BDIR)/calc_radial_corr  \
	$(BDIR)/extract_layer $(BDIR)/extract_layer_gsh \
	$(BDIR)/cmodelpower $(BDIR)/cmodelpower_gsh \
	$(BDIR)/ab2centroid $(BDIR)/modmodellmax $(BDIR)/ab2scatter \
	$(BDIR)/extract_model_depths 	$(BDIR)/extract_model_depths_gsh \
	$(BDIR)/cradialcorr $(BDIR)/cradialcorr_gsh \
	$(BDIR)/scale_model $(BDIR)/mod_modelbase \
	$(BDIR)/convert_she_model $(BDIR)/cmradialcorr 

PROGRAMS_DBG = $(BDIR)/shana.dbg $(BDIR)/test_gmt 



# 
# targets
#
#
all: obj_directories  $(PROGRAMS)

really_all: obj_directories $(PROGRAMS) $(PROGRAMS_DBG)

install: all 

# round trip tests of shsyn and shana, see tests/run_tests.sh
test: all
	bash tests/run_tests.sh $(BDIR)

# example scripts that run offline, see examples/README.md
examples: all
	bash examples/run_all.sh $(BDIR)

src/auto_proto.h:
	rm src/auto_proto.h;\
	cproto $(INCLUDES) -f2 src/*.c | grep -v main > src/auto_proto.h

obj_directories:
	if [ ! -s ./objects/ ]; then\
		mkdir objects;\
	fi;
	if [ ! -s $(ODIR) ];then \
		mkdir $(ODIR);\
	fi;\
	if [ ! -s ./bin/ ];then\
		mkdir bin;\
	fi;\
	if [ ! -s bin/$(ARCH)/ ];then \
		mkdir bin/$(ARCH);\
	fi;

clean: 
	rm -f $(ODIR)/*.o $(ODIR)/*.a



#
# individual programs
#

$(BDIR)/shana: $(SHANA_OBJS) 
	$(CC) $(SHANA_OBJS)  $(INCLUDES) \
		$(GMT_LIB) $(NETCDF_LIB) -o $@  $(MATHLIBS)  $(LDFLAGS) 

$(BDIR)/shana.dbg: $(SHANA_OBJS_DBG) 
	$(CC) $(SHANA_OBJS_DBG)  $(INCLUDES) \
		$(GMT_LIB_DBG) $(NETCDF_LIB) -o $@  $(MATHLIBS)  $(LDFLAGS) 


$(BDIR)/shsyn: $(SHSYN_OBJS) 
	$(CC)  $(SHSYN_OBJS)  $(INCLUDES) \
		$(GMT_LIB) $(NETCDF_LIB)  -o $@ $(MATHLIBS) $(LDFLAGS)

$(BDIR)/test_gmt: $(ODIR)/test_gmt.dbg.o $(ODIR)/mygrdio.dbg.o
	$(CC)  $(ODIR)/test_gmt.dbg.o $(ODIR)/mygrdio.dbg.o \
		$(INCLUDES) \
		$(GMT_LIB_DBG) $(NETCDF_LIB)  -o $@ $(MATHLIBS) $(LDFLAGS)

$(BDIR)/plotlegendre: $(ODIR)/plotlegendre.o $(ODIR)/plgndr.o $(ODIR)/gauss_legendre.o
	$(CC) $(ODIR)/plotlegendre.o  $(ODIR)/plgndr.o $(ODIR)/gauss_legendre.o \
	$(INCLUDES) $(LDFLAGS) -o $@ $(MATHLIBS)


$(BDIR)/abconvert: $(ODIR)/abconvert.o $(ODIR)/select_lms.o \
	$(ODIR)/powercorr.o  	$(ODIR)/gsh_handling.o  \
 \
	$(ODIR)/write_coefficients.o $(ODIR)/random.o $(ODIR)/stats.o
	$(CC) $(INCLUDES)  $(ODIR)/random.o $(ODIR)/write_coefficients.o $(ODIR)/powercorr.o  \
	$(ODIR)/abconvert.o  \
	$(ODIR)/select_lms.o $(ODIR)/gsh_handling.o \
	$(ODIR)/stats.o -o $@ $(LDFLAGS)

$(BDIR)/calc_pt_corr: $(ODIR)/calc_pt_corr.o $(ODIR)/select_lms.o \
	$(ODIR)/powercorr.o  	$(ODIR)/gsh_handling.o \
	$(ODIR)/write_coefficients.o $(ODIR)/random.o $(ODIR)/stats.o
	$(CC) $(INCLUDES)  $(ODIR)/powercorr.o \
	$(ODIR)/calc_pt_corr.o  $(ODIR)/select_lms.o $(ODIR)/gsh_handling.o \
	$(ODIR)/stats.o -o $@ $(MATHLIBS) $(LDFLAGS) -lz

$(BDIR)/calc_radial_corr: $(ODIR)/calc_radial_corr.o $(ABMODEL_OBJ) 
	$(CC) $(INCLUDES)  $(ABMODEL_OBJ)   \
	$(ODIR)/calc_radial_corr.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS)


$(BDIR)/abadd: src/abadd.c
	$(CC)  src/abadd.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		 -o $@ $(MATHLIBS)

$(BDIR)/cmodelcorr: $(ABMODEL_OBJ) $(ODIR)/cmodelcorr.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cmodelcorr.o -o $@ $(MATHLIBS) $(ODIR)/myopen.o $(FTRN_LIB) $(LDFLAGS)

$(BDIR)/cmodelcorr_gsh: $(ABMODEL_OBJ) $(ODIR)/cmodelcorr_gsh.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cmodelcorr_gsh.o -o $@ $(MATHLIBS) $(ODIR)/myopen.o $(FTRN_LIB) $(LDFLAGS)

$(BDIR)/cmodelmeancorr: $(ABMODEL_OBJ) $(ODIR)/cmodelmeancorr.o
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cmodelmeancorr.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS)  $(ODIR)/myopen.o

$(BDIR)/model2scatter: $(ABMODEL_OBJ) $(ODIR)/model2scatter.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/model2scatter.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o


$(BDIR)/mod_modelbase: $(ABMODEL_OBJ) $(ODIR)/mod_modelbase.o  $(ODIR)/myopen.o
	$(CC) $(INCLUDES)  \
	$(ABMODEL_OBJ)  $(ODIR)/mod_modelbase.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/cmodellinreg: $(ABMODEL_OBJ) $(ODIR)/cmodellinreg.o  \
	$(ODIR)/sphex_lin_reg.o $(ODIR)/myopen.o
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/sphex_lin_reg.o $(ODIR)/cmodellinreg.o \
	-o $@ $(MATHLIBS) $(ODIR)/myopen.o $(FTRN_LIB) $(LDFLAGS)

$(BDIR)/scale_model: $(ABMODEL_OBJ) $(ODIR)/scale_model.o
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/scale_model.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/cradialcorr: $(ABMODEL_OBJ) $(ODIR)/cradialcorr.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cradialcorr.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/cradialcorr_gsh: $(ABMODEL_OBJ) $(ODIR)/cradialcorr_gsh.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cradialcorr_gsh.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/cmradialcorr: $(ABMODEL_OBJ) $(ODIR)/cmradialcorr.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/cmradialcorr.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/extract_model_depths: $(ABMODEL_OBJ) $(ODIR)/extract_model_depths.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/extract_model_depths.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/extract_model_depths_gsh: $(ABMODEL_OBJ) $(ODIR)/extract_model_depths_gsh.o  
	$(CC) $(INCLUDES)   \
	$(ABMODEL_OBJ) $(ODIR)/extract_model_depths_gsh.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/ab2centroid: $(ODIR)/ab2centroid.o $(ODIR)/plgndr.o $(ODIR)/gauss_legendre.o
	$(CC) $(INCLUDES) $(ODIR)/plgndr.o  $(ODIR)/gauss_legendre.o $(ODIR)/ab2centroid.o  \
	-o $@ $(MATHLIBS) $(LDFLAGS)

$(BDIR)/ab2scatter: src/ab2scatter.c
	$(CC) $(CFLAGS)  $(CFLAGS_OPT) $(INCLUDES)  src/ab2scatter.c  -o $@ $(MATHLIBS) $(LDFLAGS)

$(BDIR)/modmodellmax: $(ODIR)/modmodellmax.o $(ABMODEL_OBJ) $(ODIR)/modmodellmax.o
	$(CC) $(INCLUDES)  $(ODIR)/modmodellmax.o \
	$(ABMODEL_OBJ) -o $@ $(MATHLIBS) $(ODIR)/myopen.o $(FTRN_LIB) $(LDFLAGS)

$(BDIR)/cmodelpower: $(ODIR)/cmodelpower.o  $(ABMODEL_OBJ) 
	$(CC)   $(INCLUDES)  $(ABMODEL_OBJ) \
	$(ODIR)/cmodelpower.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/cmodelpower_gsh: $(ODIR)/cmodelpower_gsh.o  $(ABMODEL_OBJ) 
	$(CC)   $(INCLUDES)  $(ABMODEL_OBJ) \
	$(ODIR)/cmodelpower_gsh.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

$(BDIR)/extract_layer: $(ODIR)/extract_layer.o $(ABMODEL_OBJ) 
	$(CC) $(INCLUDES)   \
		$(ABMODEL_OBJ) $(ODIR)/extract_layer.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS)  $(ODIR)/myopen.o

$(BDIR)/extract_layer_gsh: $(ODIR)/extract_layer_gsh.o $(ABMODEL_OBJ) 
	$(CC) $(INCLUDES)   \
		$(ABMODEL_OBJ) $(ODIR)/extract_layer_gsh.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS)  $(ODIR)/myopen.o

$(BDIR)/convert_she_model: $(ODIR)/convert_she_model.o $(ABMODEL_OBJ) 
	$(CC) $(INCLUDES)   \
		$(ABMODEL_OBJ) $(ODIR)/convert_she_model.o -o $@ $(MATHLIBS) $(FTRN_LIB) $(LDFLAGS) $(ODIR)/myopen.o

#
#
# object files
#
#
$(ODIR)/shana.o: src/shana.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(LAPACK_DEFINE) $(GMT_INC) $(OPTIONS) $(FORMATS) src/shana.c -o $@
$(ODIR)/shana.dbg.o: src/shana.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(LAPACK_DEFINE) \
	$(GMT_INC) $(OPTIONS) $(FORMATS) src/shana.c -o $@


$(ODIR)/shsyn.o: src/shsyn.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(GMT_INC) $(OPTIONS) $(FORMATS) src/shsyn.c -o $@


$(ODIR)/test_gmt.o: tests/test_gmt.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(GMT_INC) $(OPTIONS) $(FORMATS) tests/test_gmt.c -o $@

$(ODIR)/test_gmt.dbg.o: tests/test_gmt.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(GMT_INC) $(OPTIONS) $(FORMATS) tests/test_gmt.c -o $@




$(ODIR)/plotlegendre.o: src/plotlegendre.c  $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/plotlegendre.c -o $@

$(ODIR)/abconvert.o: src/abconvert.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/abconvert.c -o $@

$(ODIR)/calc_pt_corr.o: src/calc_pt_corr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/calc_pt_corr.c -o $@

$(ODIR)/calc_radial_corr.o: src/calc_radial_corr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/calc_radial_corr.c -o $@


$(ODIR)/cradialcorr.o: src/cradialcorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/cradialcorr.c -o $@

$(ODIR)/cradialcorr_gsh.o: src/cradialcorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/cradialcorr.c -DSHANA_EXPECT_GSH -o $@

$(ODIR)/cmradialcorr.o: src/cmradialcorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/cmradialcorr.c -o $@

$(ODIR)/cmodelcorr.o: src/cmodelcorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/cmodelcorr.c -o $@

$(ODIR)/cmodelcorr_gsh.o: src/cmodelcorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/cmodelcorr.c -DSHANA_EXPECT_GSH -o $@

$(ODIR)/model2scatter.o: src/model2scatter.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  \
		$(FORMATS) src/model2scatter.c -o $@

$(ODIR)/cmodellinreg.o: src/cmodellinreg.c $(HFILES)
	$(CC) -c src/cmodellinreg.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES)   $(OPTIONS) $(FORMATS) -o $@

$(ODIR)/cmodelpower.o: src/cmodelpower.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/cmodelpower.c -o $@
$(ODIR)/cmodelpower_gsh.o: src/cmodelpower.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) -DSHANA_EXPECT_GSH src/cmodelpower.c -o $@

$(ODIR)/mod_modelbase.o: src/mod_modelbase.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/mod_modelbase.c -o $@

$(ODIR)/plgndr.o: src/plgndr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/plgndr.c -o $@
$(ODIR)/plgndr.dbg.o: src/plgndr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(OPTIONS) $(FORMATS) src/plgndr.c -o $@

$(ODIR)/sphex_lin_reg.o: src/sphex_lin_reg.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/sphex_lin_reg.c -o $@


$(ODIR)/powercorr.o: src/powercorr.c	$(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) \
	$(FORMATS) src/powercorr.c -o $@

$(ODIR)/fft.o: src/fft.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/fft.c -o $@

$(ODIR)/mygrdio.o: src/mygrdio.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) $(GMT_INC) src/mygrdio.c -o $@
$(ODIR)/mygrdio.dbg.o: src/mygrdio.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(OPTIONS) $(FORMATS) $(GMT_INC) src/mygrdio.c -o $@


$(ODIR)/gauss_legendre.o: src/gauss_legendre.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/gauss_legendre.c -o $@

$(ODIR)/gauss_legendre.dbg.o: src/gauss_legendre.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(OPTIONS) $(FORMATS) src/gauss_legendre.c -o $@

$(ODIR)/spline.o: src/spline.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(GMT_INC) $(FORMATS) src/spline.c -o $@
$(ODIR)/spline.dbg.o: src/spline.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(OPTIONS) $(GMT_INC) $(FORMATS) src/spline.c -o $@

$(ODIR)/stats.o: src/stats.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(GMT_INC) $(FORMATS) src/stats.c -o $@

$(ODIR)/interpolate_she_model.o: src/interpolate_she_model.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) src/interpolate_she_model.c -o $@

$(ODIR)/read_she_model.o: src/read_she_model.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/read_she_model.c -o $@

$(ODIR)/scale_model.o: src/scale_model.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/scale_model.c -o $@

$(ODIR)/modmodellmax.o: src/modmodellmax.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/modmodellmax.c -o $@

$(ODIR)/cmodelmeancorr.o: src/cmodelmeancorr.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/cmodelmeancorr.c -o $@

$(ODIR)/extract_layer.o: src/extract_layer.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/extract_layer.c -o $@

$(ODIR)/extract_layer_gsh.o: src/extract_layer.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) -DSHANA_EXPECT_GSH src/extract_layer.c -o $@

$(ODIR)/convert_she_model.o: src/convert_she_model.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS)  $(FORMATS) src/convert_she_model.c -o $@

$(ODIR)/ab2centroid.o: src/ab2centroid.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/ab2centroid.c	-o $(ODIR)/ab2centroid.o

$(ODIR)/write_coefficients.o: src/write_coefficients.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/write_coefficients.c -o $(ODIR)/write_coefficients.o

$(ODIR)/extract_model_depths.o: src/extract_model_depths.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/extract_model_depths.c -o $@

$(ODIR)/extract_model_depths_gsh.o: src/extract_model_depths.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/extract_model_depths.c -DSHANA_EXPECT_GSH -o $@

$(ODIR)/chebyshev.o: src/chebyshev.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/chebyshev.c -o $@

$(ODIR)/splinesc.o: src/splinesc.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/splinesc.c -o $@

$(ODIR)/misc.o: src/misc.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/misc.c -o $@
$(ODIR)/misc.dbg.o: src/misc.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_DEBUG) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/misc.c -o $@

$(ODIR)/determine_coeff.o: src/determine_coeff.c $(HFILES)
	$(CC) -c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/determine_coeff.c -o $@

$(ODIR)/myopen.o: src/myopen.c $(HFILES)
	$(CC) -c src/myopen.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		 -o $(ODIR)/myopen.o

$(ODIR)/random.o: src/random.c $(HFILES)
	$(CC) -c src/random.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		 -o $(ODIR)/random.o

$(ODIR)/select_lms.o: src/select_lms.c $(HFILES)
	$(CC) -c src/select_lms.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		 -o $(ODIR)/select_lms.o

$(ODIR)/gsh_handling.o: src/gsh_handling.c $(HFILES)
	$(CC) -c src/gsh_handling.c $(CFLAGS) $(CFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		 -o $(ODIR)/gsh_handling.o



$(ODIR)/splinesf.o: src/splinesf.F
	$(F77) -c $(FFLAGS) $(FFLAGS_OPT) $(INCLUDES) $(OPTIONS) $(FORMATS) \
		src/splinesf.F -o $@
