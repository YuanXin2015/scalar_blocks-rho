# Installing dependencies and building the fork (Linux / macOS)

This builds the `--eval-rho` fork (the `build/scalar_blocks` binary, with the
`--eval-rho`, `--delta-list`, and `--eval-rho-symbolic` modes).  It uses the
bundled [waf](https://waf.io) build system — no system-wide install of the tool
is needed, only its dependencies.

> Tested end-to-end on Linux (GCC 13, from-source deps into a local prefix — see
> [BUILD.md](BUILD.md)).  The Homebrew (macOS) and apt (Linux-with-root) routes
> below follow the upstream `../../Install.md` and standard package layouts; they
> are the recommended paths but were not re-run in this environment, so verify the
> `waf configure` output (it prints `yes`/`not found` for each dependency).

## Requirements

| Dependency | Why | Notes |
|---|---|---|
| C++17 compiler | the code | GCC ≥ 9 (9.2/10.2/12.2/13 known good) or a C++17 Clang (Apple Clang 12+) |
| [Boost](https://www.boost.org) | `program_options` (compiled) + `math`/`multiprecision` (headers) | versions 1.66–1.81 tested; **avoid 1.69–1.73** (multi-core perf bug) |
| [GMP](https://gmplib.org) | arbitrary precision (`boost::multiprecision::mpf_float`) | C bindings only |
| [Eigen](https://eigen.tuxfamily.org) | linear algebra in the pole-shift path | header-only |
| [Trilinos/Sacado](https://trilinos.org) | automatic differentiation (`Sacado::Tay::Taylor`) | **Sacado only** is needed |
| Python 3 | runs the bundled `waf` | — |
| CMake | **only** to build Trilinos from source | not needed if Trilinos comes from a package manager |

**MPFR is NOT required** (the block arithmetic uses GMP's `mpf`, not MPFR).

---

## macOS (Homebrew)

```sh
brew install gcc gmp boost eigen python trilinos
```

Then configure `waf` against the Homebrew prefixes and build (works on both Apple
Silicon `/opt/homebrew` and Intel `/usr/local` — `brew --prefix` resolves either):

```sh
cd scalar_blocks
python3 ./waf configure \
  --boost-dir="$(brew --prefix boost)" \
  --gmp-dir="$(brew --prefix gmp)" \
  --eigen-incdir="$(brew --prefix eigen)/include/eigen3" \
  --trilinos-dir="$(brew --prefix trilinos)"
python3 ./waf build -j"$(sysctl -n hw.ncpu)"
```

macOS notes:
- The configure step prints a line per dependency; all must say `yes`.
- **Sacado header:** `waf` looks for `Sacado_No_Kokkos.hpp` and a `sacado` library
  under the Trilinos prefix. If a very new Homebrew Trilinos has renamed/relocated
  it, either pass `--trilinos-incdir`/`--trilinos-libdir` explicitly, or
  `--trilinos-libs "sacado"` (the tool also falls back to
  `trilinos_teuchoscomm trilinos_teuchoscore trilinos_kokkoscore`).
- To use Homebrew GCC instead of Apple Clang:
  `CXX="$(brew --prefix gcc)/bin/g++-14" python3 ./waf configure ...`.

---

## Linux with root (Debian / Ubuntu)

```sh
sudo apt-get update
sudo apt-get install -y g++ python3 \
  libgmp-dev libeigen3-dev libboost-all-dev \
  libtrilinos-sacado-dev libtrilinos-teuchos-dev libtrilinos-kokkos-dev
cd scalar_blocks
python3 ./waf configure            # waf finds the system libraries automatically
# If Sacado headers live under /usr/include/trilinos, add:
#   --trilinos-incdir=/usr/include/trilinos --trilinos-libdir=/usr/lib/x86_64-linux-gnu
python3 ./waf build -j"$(nproc)"
```

If your distro lacks the `libtrilinos-*` packages, use the no-root route below
(build Sacado from source).

---

## Linux without root (everything into a local prefix)

Build GNU m4, GMP, Eigen, Boost, a prebuilt CMake, and a Sacado-only Trilinos into
a `$PREFIX` you own (e.g. on a large scratch disk), then point `waf` at it.  The
full, idempotent, scripted recipe — and the gotchas encountered — are in
[BUILD.md](BUILD.md).  In short:

```sh
PREFIX=/path/you/own/deps
export PATH="$PREFIX/bin:$PATH"           # for a locally built m4/cmake
cd scalar_blocks
python3 ./waf configure \
  --boost-dir="$PREFIX" --gmp-dir="$PREFIX" \
  --eigen-incdir="$PREFIX/include/eigen3" --trilinos-dir="$PREFIX"
python3 ./waf build -j"$(nproc)"
export LD_LIBRARY_PATH="$PREFIX/lib"      # needed at run time for the local .so's
```

---

## Configure + build (all platforms)

- The bundled build entry point is `python3 ./waf configure` then
  `python3 ./waf build -jN`; the binary lands at `build/scalar_blocks`.
- The `wscript` stamps a version via `git describe --dirty`.  A **shallow clone
  has no tags**, so if configure aborts with
  `git describe ... exit status 128`, create an annotated tag first:
  ```sh
  git tag -a v1.0 -m v1.0
  ```
- To reconfigure from scratch: `python3 ./waf distclean` then configure again.

## Verify the build

```sh
build/scalar_blocks --help          # should list --eval-rho, --delta-list, --eval-rho-symbolic
build/scalar_blocks --eval-rho --dim 3 --delta-12 0 --delta-34 0 --delta 1.5 \
   --spin-ranges 0-2 --z 0.5 --zbar 0.5 --order 40 --poles 40 --max-derivs 1 \
   --num-threads 4 --precision 200 -o /tmp/sbtest
# Expect: blockValue[0] = 0.07333208505728605...
```
(macOS: prefix the run with `DYLD_LIBRARY_PATH` instead of `LD_LIBRARY_PATH` if a
library isn't found; usually unnecessary with Homebrew installs.)

For the full numerical verification suite (independent oracles), see
[verify/VERIFICATION.md](verify/VERIFICATION.md).

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| GMP configure: `No usable m4 in $PATH` | install `m4` (`brew install m4` / `apt-get install m4`) or build it (BUILD.md) |
| `git describe --dirty ... exit status 128` (configure) | shallow clone / only lightweight tags → `git tag -a v1.0 -m v1.0` |
| waf: `Could not find Trilinos` | point `--trilinos-dir` (or `--trilinos-incdir`/`--trilinos-libdir`) at the install; ensure `Sacado_No_Kokkos.hpp` + a `sacado` lib exist; try `--trilinos-libs "sacado"` |
| waf: `Checking for Boost ... not found` | pass `--boost-dir` / `--boost-incdir` / `--boost-libdir`; ensure `program_options` is built |
| Poor multi-core scaling | Boost 1.69–1.73 — use 1.66–1.68 or ≥ 1.74 |
| Runtime: shared library not found | add the deps `lib` dir to `LD_LIBRARY_PATH` (Linux) or `DYLD_LIBRARY_PATH` (macOS) |
