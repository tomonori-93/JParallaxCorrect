if [ -e lib ]; then
   rm -r lib
fi
cd src
mkdir ../lib
gfortran -O3 -fPIC -c parallax_core.f90
gfortran -O3 -fPIC -c c_interface.f90
gfortran -shared parallax_core.o c_interface.o -o ../lib/libparallax.so
