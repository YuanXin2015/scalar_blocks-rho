#!/bin/bash

./build/scalar_blocks --dim 2 --order 60 --max-derivs 6 --spin-ranges 0-10 --poles 20 --delta-12 0.8791  --delta-34 1.5791 --num-threads=4 -o tests/even_dims --precision=665
./build/scalar_blocks --dim 4 --order 60 --max-derivs 6 --spin-ranges 0-10 --poles 20 --delta-12 0.8791  --delta-34 1.5791 --num-threads=4 -o tests/even_dims --precision=665
./build/scalar_blocks --dim 6 --order 60 --max-derivs 6 --spin-ranges 0-10 --poles 20 --delta-12 0.8791  --delta-34 1.5791 --num-threads=4 -o tests/even_dims --precision=665
./build/scalar_blocks --dim 8 --order 60 --max-derivs 6 --spin-ranges 0-10 --poles 20 --delta-12 0.8791  --delta-34 1.5791 --num-threads=4 -o tests/even_dims --precision=665
