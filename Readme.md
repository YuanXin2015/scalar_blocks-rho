# scalar_blocks — (ρ, ρ̄) evaluation fork

This is a fork of [bootstrapcollaboration/scalar_blocks](https://gitlab.com/bootstrapcollaboration/scalar_blocks)
that adds an **`--eval-rho`** mode: it **evaluates a conformal block at a chosen point**
`(ρ, ρ̄)` — equivalently `(r, η)` or `(z, z̄)` — for a given exchanged dimension `Δ`, returning the
number `G_{Δ,L}(ρ, ρ̄)` per spin, instead of the upstream's table of `z,z̄` derivatives at the
crossing-symmetric point. **All `Δ`-poles are kept** (no truncation): the radial cutoff and the
pole count are both set by `--order`, so the value is exact to arbitrary precision as `--order` grows
(error `~ r^{order+1}`).

```
build/scalar_blocks --eval-rho --dim 3 --delta 1.5 --spin-ranges 0-4 \
   --z 0.5 --zbar 0.5  --order 80 --poles 80 --max-derivs 1 \
   --delta-12 0 --delta-34 0 --num-threads 8 --precision 665 -o output
```

| | |
|---|---|
| Usage & flags | [`RHO_FORK_README.md`](RHO_FORK_README.md) |
| How it works / design | [`doc/rho-fork/DESIGN.md`](doc/rho-fork/DESIGN.md) |
| Install & build (Linux / macOS) | [`doc/rho-fork/INSTALL.md`](doc/rho-fork/INSTALL.md) |
| Verification (6 independent checks, agreement to ~190 digits) | [`doc/rho-fork/verify/VERIFICATION.md`](doc/rho-fork/verify/VERIFICATION.md) |

For summing over many exchanged operators at a fixed point, two extra modes reuse
the (Δ‑independent) recursion: **`--delta-list "d1,d2,…"`** evaluates many Δ in one
build, and **`--eval-rho-symbolic`** emits the analytic‑in‑Δ form
`G = r^Δ(A_L + Σ c1ᵢ/(Δ−pᵢ) + c2ᵢ/(Δ−pᵢ)²)` per spin. See
[`RHO_FORK_README.md`](RHO_FORK_README.md#summing-over-many-operators).

The legacy `z,z̄`-derivative output is preserved bit-for-bit (verified against pristine upstream).
Everything below is the original upstream README.

---

## Upstream README

C++ re-implementation of scalar blocks code.

Installation instructions are detailed in [Install.md](Install.md).

Mathematical details about the computed blocks are described in [Conventions.pdf](doc/conventions.pdf).

Some technical notes on the behavior of the program are collected in [Behavior.md](Behavior.md)

Running the executable with the `--help` option should print out all
of the options.  A simple example that uses 4 threads and should
finish quickly is
   
    ./build/scalar_blocks --dim 3 --order 5 --max-derivs 6 --spin-ranges 0-21 --poles 6 --delta-12 0.8791  --delta-34 0.8791 --num-threads=4 -o output --precision=665

The results will be in the directory `output/`.

`scalar_blocks` is also included available as a [Docker image](https://hub.docker.com/r/bootstrapcollaboration/scalar_blocks),
which can be downloaded as
    
    docker pull bootstrapcollaboration/scalar_blocks:master

To use the docker
image, you need to map your local directory into a place in the docker
image.  A good default is `/usr/local/share/scalar_blocks`.  Mapping
your current directory onto `/usr/local/share/scalar_blocks` is
done with the `-v` option

    -v $PWD:/usr/local/share/scalar_blocks

The full command line then is

    docker run -v $PWD:/usr/local/share/scalar_blocks bootstrapcollaboration/scalar_blocks:master scalar_blocks --dim 3 --order 5 --max-derivs 6 --spin-ranges 0-21 --poles 6 --delta-12 0.8791  --delta-34 0.8791 --num-threads=4 -o /usr/local/share/scalar_blocks/output --precision=665

which will write the output into `output`.  Note that the files may be
owned by root.
