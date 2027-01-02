#!/bin/sh

script_dir=$(CDPATH= cd -P -- "$(dirname -- "$0")" && pwd -P) || exit 1
exec "${PYTHON:-python3}" "$script_dir/app.py"
