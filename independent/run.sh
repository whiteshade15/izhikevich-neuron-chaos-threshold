#!/bin/bash
# Needs gmpy2, numpy and scipy. A few minutes.
set -e
cd "$(dirname "$0")"
python3 constants.py
python3 laps.py | grep -E "^d=|^ln"
