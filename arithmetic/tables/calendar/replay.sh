#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
cleanup_calendar_workspace() {
    for name in result oracle bench
    do
        if test -f "$tmp/$name"
        then
            unlink "$tmp/$name"
        fi
    done
    rmdir "$tmp"
}
trap cleanup_calendar_workspace EXIT
python3 -IB -S calendar_test.py "$tmp/oracle" >"$tmp/result"
diff -u calendar_test.txt "$tmp/result"
cat "$tmp/result"
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -pedantic date_bench.cpp -o "$tmp/bench"
"$tmp/bench" "$tmp/oracle"
