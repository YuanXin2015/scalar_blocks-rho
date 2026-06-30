# SKILL: Build `scalar_blocks` from source with no root / no dev headers

Context: a fresh Ubuntu 24.04 box with gcc/g++/make/git/python3 but **no sudo, no
dev headers, no cmake, no m4**.  Build everything into a local prefix on a big
disk (here BeeGFS).  Verified 2026-06-29; full deps build is ~4 minutes.

## Prefix layout
```
PREFIX=/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/deps   # install
BUILD=.../build-deps                                               # scratch
DL=.../downloads                                                   # tarballs
export PATH="$PREFIX/cmake/bin:$PREFIX/bin:$PATH"
```

## Dependency build order (each into $PREFIX)
1. **CMake** — download the prebuilt linux-x86_64 tarball (no compile):
   `cmake-3.30.5-linux-x86_64.tar.gz`, extract into `$PREFIX/cmake`.
2. **GNU m4 1.4.19** — `./configure --prefix=$PREFIX && make -j && make install`.
   *GMP's configure fails with "No usable m4 in $PATH" without this* — the #1 gotcha.
3. **GMP 6.3.0** — `./configure --prefix=$PREFIX --enable-cxx && make -j && make install`.
4. **MPFR 4.2.1** — `./configure --prefix=$PREFIX --with-gmp=$PREFIX && make -j && make install`.
   (scalar_blocks uses GMP's `mpf_float`, not MPFR, so MPFR is optional, but cheap.)
5. **Eigen 3.4.0** — header-only: `cmake -S . -B b -DCMAKE_INSTALL_PREFIX=$PREFIX; cmake --install b`
   → headers land in `$PREFIX/include/eigen3`.
6. **Boost 1.81.0** — `./bootstrap.sh --prefix=$PREFIX --with-libraries=system,program_options`
   then `./b2 -j48 --with-system --with-program_options cxxstd=17 link=shared,static install`.
   Only `program_options` (and `system`) are non-header-only.
7. **Trilinos/Sacado** (the autodiff dep) — shallow clone
   `git clone --depth 1 --branch trilinos-release-14-4-branch https://github.com/trilinos/Trilinos.git`
   (~1.1 GB), then Sacado-only cmake:
   ```
   cmake -DCMAKE_INSTALL_PREFIX=$PREFIX -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 \
     -DBUILD_SHARED_LIBS=ON -DTrilinos_ENABLE_Sacado=ON -DTrilinos_ENABLE_Kokkos=OFF \
     -DTrilinos_ENABLE_Teuchos=OFF -DTrilinos_ENABLE_ALL_OPTIONAL_PACKAGES=OFF \
     -DTrilinos_ENABLE_TESTS=OFF -DTrilinos_ENABLE_EXAMPLES=OFF -DTrilinos_ENABLE_Fortran=OFF \
     -DTPL_ENABLE_MPI=OFF $SRC
   make -j48 && make install
   ```
   This installs `$PREFIX/include/Sacado_No_Kokkos.hpp` and `$PREFIX/lib/libsacado.so`
   (the header + lib that waf's `trilinos` tool looks for).  Sacado-only is fast (~20 s).

## Configure + build scalar_blocks (uses the bundled `waf`)
```
cd scalar_blocks
git tag -a sb-rho-fork -m base          # waf runs `git describe --dirty`; a shallow
                                        # clone has NO tags -> create an ANNOTATED tag
python3 ./waf configure --boost-dir=$PREFIX --gmp-dir=$PREFIX \
        --eigen-incdir=$PREFIX/include/eigen3 --trilinos-dir=$PREFIX
python3 ./waf build -j48               # -> build/scalar_blocks
export LD_LIBRARY_PATH=$PREFIX/lib     # (rpath is set, but harmless to add)
./build/scalar_blocks --help
```

## Gotchas (symptom → cause → fix)
* `configure: error: No usable m4 in $PATH` (GMP) → m4 missing → build GNU m4 first (step 2).
* `git describe --dirty ... returned non-zero exit status 128` (waf configure) →
  shallow clone has no tags, or only *lightweight* tags → create an **annotated**
  tag (`git tag -a ... -m ...`); `git describe` ignores lightweight tags by default.
* waf "Checking for Trilinos with libs=['sacado'] : not found" → Sacado not installed
  to `$PREFIX/{include,lib}` or built with Kokkos on → use the Sacado-only cmake above.
* Boost perf bug: avoid versions 1.69–1.73 (multi-core regression). 1.81 is fine.
* The whole deps build is scripted in
  `/mnt/beegfs/project/yxin/eval-boot/scalar-blocks-mod/build_deps_1.sh` (m4/gmp/mpfr/eigen/boost)
  and `build_deps_2.sh` (Trilinos) — idempotent (skip-if-already-built).
