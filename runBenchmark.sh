#!/bin/bash
# Builds gzstream (if needed) and libgabBenchmark, then runs it.
# Does not touch the project's own Makefile or library sources.
#
# Usage: ./runBenchmark.sh [scale]
#   scale : optional iteration-count multiplier passed through to the binary
#           (e.g. "./runBenchmark.sh 0.05" for a fast smoke test)
set -e

cd "$(dirname "$0")"

if [ ! -f gzstream/libgzstream.a ]; then
    echo "Building gzstream..."
    make -C gzstream/ CXX="${CXX:-g++}" CPPFLAGS="-I. -O" >/dev/null
fi

echo "Building libgabBenchmark..."
${CXX:-g++} -std=c++17 -Wall -O3 -I. -Igzstream/ \
    libgabBenchmark.cpp gzstream/gzstream.o -lz \
    -o libgabBenchmark

echo "Running libgabBenchmark..."
./libgabBenchmark "$@"
