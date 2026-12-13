#!/usr/bin/env python3
"""Moved to tools/junction_table.py (2026-12-13: the pipeline runs it). This file keeps the old path and module name working."""
import os, runpy
globals().update(runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'junction_table.py'), run_name=__name__))
