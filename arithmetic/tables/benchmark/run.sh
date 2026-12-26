#!/bin/sh
set -eu
# Default runs six variants over three output schedules. --check runs validation under sanitizers.
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
: "${CXX:=c++}"
case "${1:-}" in
  "") set -- -O3 ;;
  --check) set -- -O2 -fsanitize=undefined,address -fno-sanitize-recover=all ;;
  *) echo "usage: sh run.sh [--check]" >&2; exit 2 ;;
esac
uname -sm
if [ "$(uname -s)" = Darwin ]; then sysctl -n machdep.cpu.brand_string; fi
"$CXX" --version | head -n 1
echo "C++17 $*"
"$CXX" -std=c++17 -Wall -Wextra -Wpedantic "$@" stream.cpp -o "$build/stream"
if [ "$1" = -O3 ]; then "$build/stream"; else "$build/stream" --check; fi
