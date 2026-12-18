AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(ROOTSYS)/lib

pkginclude_HEADERS = \
  AnaTreev3.h \
  AnaUtils.h \
  HijingTowerScale.h \
  MbdTTGainOverride.h \
  RhoUECalibEventVeto.h

lib_LTLIBRARIES = \
  libmyana.la

# AnaTreev3: the tree maker; AnaUtils: helpers shared with the offline macros;
# RhoUECalibEventVeto, MbdTTGainOverride: the skim selection and the TTGain = 1 override
# (copies of coresoftware calibrations/jets/rho_ue_calib at a482714fc, see README.md)
libmyana_la_SOURCES = \
  AnaTreev3.cc \
  AnaUtils.cc \
  HijingTowerScale.cc \
  MbdTTGainOverride.cc \
  RhoUECalibEventVeto.cc

libmyana_la_LIBADD = \
  -lfun4all \
  -lphool \
  -lcalo_io \
  -lcalotrigger_io \
  -lcentrality_io \
  -lcdbobjects \
  -ljetbase \
  -ljetbackground_io \
  -ljetbackground \
  -lglobalvertex_io \
  -lglobalvertex \
  -lmbd \
  -lmbd_io \
  -lzdcinfo_io \
  -lphhepmc_io \
  -lphhepmc \
  -lSubsysReco \
  -lfastjet \
  -lfastjettools

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libmyana.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
