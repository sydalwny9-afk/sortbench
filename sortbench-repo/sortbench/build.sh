#!/usr/bin/env bash
# One build line. IPS4o is optional: it is 19 headers, so it only joins the
# build when the vendored copy is present.
set -euo pipefail
cd "$(dirname "$0")"

FLAGS="-O3 -std=c++17 -Wall -Wextra -pthread -isystem third_party"

if [ -f third_party/ips4o.hpp ]; then
  echo "g++ $FLAGS -DSORTBENCH_HAVE_IPS4O sortbench.cpp -o sortbench -latomic"
  g++ $FLAGS -DSORTBENCH_HAVE_IPS4O sortbench.cpp -o sortbench -latomic
  echo "built ./sortbench with six sorters (IPS4o included)"
else
  echo "g++ $FLAGS sortbench.cpp -o sortbench"
  g++ $FLAGS sortbench.cpp -o sortbench
  echo "built ./sortbench with five sorters (no IPS4o: third_party/ips4o.hpp is missing)"
fi
