#!/usr/bin/env bash
set -euo pipefail
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
cp build/casper.so .

