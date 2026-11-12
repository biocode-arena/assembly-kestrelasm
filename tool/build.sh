#!/bin/bash
# Builds the KestrelAsm binary into ./bin (inside the tool directory).
# libstdc++/libgcc/libgomp are linked statically so the binary does not
# depend on the runtime library search path.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
CXX=${CXX:-g++}
$CXX -O3 -march=x86-64-v2 -std=c++17 -fopenmp -pthread -c src/main.cpp -o bin/main.o
GOMP=$($CXX -print-file-name=libgomp.a)
if [ -f "$GOMP" ]; then
  $CXX -o bin/kestrel bin/main.o -static-libstdc++ -static-libgcc "$GOMP" -pthread -ldl
else
  $CXX -o bin/kestrel bin/main.o -static-libstdc++ -static-libgcc -fopenmp -pthread
fi
rm -f bin/main.o
