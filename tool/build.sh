#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p bin
g++ -O3 -march=x86-64-v3 -mtune=native -fopenmp -std=c++17 -Wno-ignored-attributes -o bin/protsearch src/main.cpp
