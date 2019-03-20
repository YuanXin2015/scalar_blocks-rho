C++ re-implementation of scalar blocks code.

Installation instructions are detailed in [Install.md](Install.md).

Running the executable with the `--help` option should print out all
of the options.  A simple example that uses 4 threads and should
finish quickly is
   
    ./build/scalar_blocks --dim 3 --order 5 --max-derivs 6 --spin-ranges 0-21 --poles 6 --delta-12 0.8791  --delta-34 0.8791 --num-threads=4 -o output --precision=665

The results will be in the directory `output/`.
