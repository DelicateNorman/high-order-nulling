#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B certify.py
python3 -B trial.py
python3 -B quad.py
python3 -B controls.py
