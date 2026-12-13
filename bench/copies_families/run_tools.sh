#!/bin/bash
# Moved to tools/run_tools.sh (2026-12-13: the pipeline runs it); this file keeps the old path working.
exec bash "$(dirname "$0")/../../tools/run_tools.sh" "$@"
