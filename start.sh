#!/bin/sh

script_dir=$(CDPATH= cd -P -- "$(dirname -- "$0")" && pwd -P) || exit 1
exec sh "$script_dir/tools/wechat_workbench/start.sh"
