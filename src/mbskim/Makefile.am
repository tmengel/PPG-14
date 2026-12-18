AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

lib_LTLIBRARIES = libmbskim.la

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

libmbskim_la_LIBADD = \
  -lcalotrigger \
  -lcalotrigger_io \
  -lffaobjects \
  -lffarawobjects \
  -lfun4all \
  -lglobalvertex_io \
  -lmbd_io \
  -lphool \
  -lSubsysReco

libmbskim_la_SOURCES = \
  MBSkimFilter.cc \
  MBSkimNodeGuard.cc

pkginclude_HEADERS = \
  MBSkimFilter.h \
  MBSkimNodeGuard.h

BUILT_SOURCES = \
  testexternals.cc

testexternals_SOURCES = \
  testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_LDADD = \
  libmbskim.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
