#!/bin/sh
set -eu
if [ "${1:-system}" = scipy ]; then
  libdir=$(python -c "from pathlib import Path;import scipy;print(Path(scipy.__file__).parent.parent/'scipy.libs')")
  g++ -std=c++17 -O3 -Wall -Wextra -march=native -DSCIPY_BLAS spin.cpp "$libdir"/libscipy_openblas-*.so -Wl,-rpath,"$libdir" -o spin
else
  g++ -std=c++17 -O3 -Wall -Wextra -march=native spin.cpp -llapack -lblas -o spin
fi
