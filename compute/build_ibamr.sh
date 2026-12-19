#!/usr/bin/env bash
set -euo pipefail

rm -rf /opt/ibamr-src /tmp/ibamr-build /opt/ibamr
git clone --depth 1 https://github.com/IBAMR/IBAMR.git /opt/ibamr-src

mkdir -p /tmp/ibamr-build
cd /tmp/ibamr-build

cmake -GNinja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX=/opt/ibamr \
  -DIBAMR_ENABLE_TESTING=OFF \
  -DIBAMR_ENABLE_DOCUMENTATION=OFF \
  -DLIBMESH_ROOT=/libmesh \
  -DLIBMESH_METHOD=OPT \
  -DHYPRE_ROOT=/petsc/ \
  -DPETSC_ROOT=/petsc/ \
  -DSAMRAI_ROOT=/samrai \
  -DCMAKE_CXX_FLAGS="-O2 -DNDEBUG -Wno-deprecated-declarations" \
  -DCMAKE_Fortran_FLAGS="-O3 -Wno-unused-parameter -Wno-compare-reals" \
  /opt/ibamr-src

ninja -j6
ninja install

rm -rf /opt/ibamr-src /tmp/ibamr-build
echo "IBAMR libraries installed to /opt/ibamr!"
ls -lh /opt/ibamr/lib/
