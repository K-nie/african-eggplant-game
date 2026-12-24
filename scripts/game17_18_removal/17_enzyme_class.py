#!/usr/bin/env python3
"""scripts/74 process() on the regenerated organ-contrast table only (scripts/40 writes it without enzyme_class)."""
import importlib.util, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("m74", ROOT / "scripts/74_add_class_column.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.process("results/tables/Table_P1_organ_contrast.tsv")
