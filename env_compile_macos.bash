#!/bin/bash
########################################################################
# Compilation environment for neXtSIM on macOS (Apple Silicon, Homebrew)
# Native equivalent of nextsim-env/docker/Dockerfile + ./Dockerfile.
#
# One-time install of dependencies:
#   brew install open-mpi boost boost-mpi netcdf netcdf-cxx gmsh libomp cmake
#
# Usage (from the nextsim root directory):
#   source env_compile_macos.bash
#   nextsim_build -j8     (not a plain top-level make: see nextsim_build below)
########################################################################

BREW=$(brew --prefix)

export NEXTSIMDIR=$(pwd)

# Compilers: Homebrew Open MPI wrappers around Apple clang
export CC=mpicc
export CXX=mpicxx
export FC=mpifort

# OpenMP: Apple clang rejects a bare -fopenmp, so pass it with -Xclang and
# link Homebrew's libomp. Keep "-Xclang -fopenmp" directly before the libomp
# -I flag: contrib/bamg filters out the "-fopenmp" token, and the leftover
# -Xclang then only forwards that -I to the compiler front end.
LIBOMP_DIR=${BREW}/opt/libomp
# (contrib/mapx calls unlink() without <unistd.h>; clang treats that as an error)
export CFLAGS="-O3 -fPIC -Wno-error=implicit-function-declaration"
export CCFLAGS="${CFLAGS}"
export CXXFLAGS="-O3 -pthread -fPIC -Xclang -fopenmp -I${LIBOMP_DIR}/include"
export LDFLAGS="-L${LIBOMP_DIR}/lib -lomp -Wl,-rpath,${LIBOMP_DIR}/lib"

# MPI
export MPI_DIR=${BREW}/opt/open-mpi
export MPI_INC_DIR=${MPI_DIR}/include
export MPI_LIB_DIR=${MPI_DIR}/lib
export OPENMPI_INCLUDE_DIR=${MPI_INC_DIR}
export OPENMPI_LIB_DIR=${MPI_LIB_DIR}

# Boost (boost-mpi installs into the same prefix)
export BOOST_DIR=${BREW}
export BOOST_INCDIR=${BOOST_DIR}/include
export BOOST_LIBDIR=${BOOST_DIR}/lib

# Boost.System is header-only and Boost >= 1.89 no longer ships libboost_system,
# but the Makefiles link -lboost_system: provide an empty stub library.
NEXTSIM_SHIM_LIB=${HOME}/.local/opt/nextsim-shims/lib
if [ ! -e ${NEXTSIM_SHIM_LIB}/libboost_system.a ]; then
    mkdir -p ${NEXTSIM_SHIM_LIB}
    echo "void nextsim_boost_system_stub(void){}" > ${NEXTSIM_SHIM_LIB}/stub.c
    cc -c ${NEXTSIM_SHIM_LIB}/stub.c -o ${NEXTSIM_SHIM_LIB}/stub.o
    ar rcs ${NEXTSIM_SHIM_LIB}/libboost_system.a ${NEXTSIM_SHIM_LIB}/stub.o
    rm -f ${NEXTSIM_SHIM_LIB}/stub.c ${NEXTSIM_SHIM_LIB}/stub.o
fi
export LDFLAGS="${LDFLAGS} -L${NEXTSIM_SHIM_LIB}"

# Gmsh
export GMSH_DIR=${BREW}/opt/gmsh
export GMSH_LIB_DIR=${GMSH_DIR}/lib

# NetCDF. Homebrew names the C++ library libnetcdf-cxx4, but the Makefile
# links -lnetcdf_c++4, so point NETCDF_CXX_DIR at a small symlink shim.
export NETCDF_DIR=${BREW}/opt/netcdf
NCXX=${BREW}/opt/netcdf-cxx
export NETCDF_CXX_DIR=${HOME}/.local/opt/netcdf-cxx-nextsim
if [ ! -e ${NETCDF_CXX_DIR}/lib/libnetcdf_c++4.dylib ]; then
    mkdir -p ${NETCDF_CXX_DIR}/lib
    ln -sfn ${NCXX}/include ${NETCDF_CXX_DIR}/include
    ln -sf ${NCXX}/lib/libnetcdf-cxx4.dylib ${NETCDF_CXX_DIR}/lib/libnetcdf_c++4.dylib
fi

# Runtime paths (as in the Dockerfile)
export NEXTSIM_MESH_DIR=${NEXTSIM_MESH_DIR:-${NEXTSIMDIR}/mesh}
export NEXTSIM_DATA_DIR=${NEXTSIM_DATA_DIR:-${NEXTSIMDIR}/data}
export PATH=${NEXTSIMDIR}/model/bin:${PATH}

unset USE_OASIS USE_AEROBULK USE_ENSEMBLE

# Build helper. macOS file systems are case-insensitive, so bamg's
# DataSet.cpp/Options.cpp and the model's dataset.cpp/options.cpp would share
# objs/dataset.o and objs/options.o. Build bamg in its own objs/.deps dirs.
#   nextsim_build [-jN]     e.g. nextsim_build -j8
nextsim_build() {
    make -C ${NEXTSIMDIR}/contrib/bamg/src OBJECTDIR=${NEXTSIMDIR}/objs/bamg/ DEPENDDIR=${NEXTSIMDIR}/.deps/bamg/ "$@" &&
    make -C ${NEXTSIMDIR}/contrib/mapx/src "$@" &&
    make -C ${NEXTSIMDIR}/core/src "$@" &&
    make -C ${NEXTSIMDIR}/model "$@"
}
