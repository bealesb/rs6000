#!/usr/bin/env bash

set -eu

# Compiler
CC=${CC:-gcc}

# Compiler flags
CFLAGS=(-Wall -Wextra -O0 -g -std=c11)

# Source files
SRC=(
    gbc.c
    gex.c
    gio.c
    grid.c
    gutil.c
)

# Output executable
OUT="myGrid"

# Compile and link
"$CC" "${CFLAGS[@]}" "${SRC[@]}" -o "$OUT" -lm

echo "Build successful: $OUT"
