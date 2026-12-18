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
  HijingTowerLoader.h \
  SimEpdGeom.h

lib_LTLIBRARIES = \
  libembedana.la

libembedana_la_SOURCES = \
  HijingTowerLoader.cc \
  SimEpdGeom.cc

libembedana_la_LIBADD = \
  -lfun4all \
  -lphool \
  -lffaobjects \
  -lcalo_io \
  -lcalotrigger_io \
  -lcentrality_io \
  -lepd_io \
  -leventplaneinfo_io \
  -lglobalvertex_io \
  -ljetbase_io \
  -lg4detectors_io \
  -lphg4hit \
  -lSubsysReco

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libembedana.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
