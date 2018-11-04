
* [Requirements](#requirements)
* [Installation](#installation)

# Requirements

Scalar Blocks requires

- A modern C++ compiler with C++ 14 support.  SDPB has been tested with
  GCC 7.3.0, and 8.2.0.

- [Boost C++ Libraries](http://www.boost.org/) Please be sure that the
  boost library is compiled with the same C++ compiler you are using.

- [The GNU Multiprecision Library](https://gmplib.org/) This is used
  by the Boost multiprecision library.  Only the C bindings are
  required.

- [Python](https://python.org) (2.7 or later).

- [CMake](https://cmake.org/)

- [Trilinos](https://trilinos.org/) Scalar blocks only uses
  [Sacado](https://trilinos.org/packages/sacado/) for automatic
  differentiation.

Scalar Blocks has only been tested on Linux (Debian buster and Centos
7).  In principle, it should be installable on Mac OS X using a
libraries from a package manager such as [Homebrew](https://brew.sh).


# Installation

1. Download the latest release of Trilinos from git

    `git clone --branch trilinos-release-12-12-branch https://github.com/trilinos/Trilinos.git`
    
2. Make the build directory and cd into it.

    `mkdir -p Trilinos/build`
    `cd Trilinos/build`
    
3. Configure Trilinos.  We only need Sacado, so we turn off everything else.

    `cmake -DTrilinos_ENABLE_Sacado=ON -DTrilinos_ENABLE_Kokkos=OFF -DTrilinos_ENABLE_Teuchos=OFF -DCMAKE_INSTALL_PREFIX=../trilinos_bin ..`

4. Build and install Trilinos

    `make && make install`

5. Download the Scalar Blocks

    `cd ../..`
    `git clone https://gitlab.com/bootstrapcollaboration/scalar_blocks.git`
    `cd scalar_blocks`

6. Configure the project using the included version of
   [waf](https://waf.io).  Waf can usually find libraries that are in
   system directories, but it needs direction for everything else is.
   If you are having problems, running `python ./waf --help` will give
   you a list of options.
   
   On Yale, a working command is

    `./waf configure --trilinos-dir=$HOME/project/trilinos_bin --boost-includes=$BOOST_INC
_DIR --boost-libs=$BOOST_LIB_DIR`

    and on Debian buster, it is

    `CXX=mpicxx python ./waf configure`
    

7. Type `python ./waf` to build the executable in `build/scalar_blocks`.  Running
   
     `./build/scalar_blocks --help`
   
   should give you a usage message.
