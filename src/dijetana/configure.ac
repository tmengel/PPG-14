AC_INIT(dijetana,[1.00])
AC_CONFIG_SRCDIR([configure.ac])

AM_INIT_AUTOMAKE
AC_PROG_CXX(CC g++)

LT_INIT([disable-static])

dnl   the headers are checked with the flags of the other packages (target "check")
if test $ac_cv_prog_gxx = yes; then
   CXXFLAGS="$CXXFLAGS -Wall -Werror -Wextra -Wshadow"
fi

AC_CONFIG_FILES([Makefile])
AC_OUTPUT
