"""Run the source release tests from the repository root."""
import argparse
import unittest
from pathlib import Path
from test_spef_review import FILES

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--require-spef", action="store_true")
    args = parser.parse_args()
    if args.require_spef:
        for name in FILES:
            if not (Path("..") / name).is_file():
                parser.error(f"missing {name}, see benchmarks/README.md")
    loader = unittest.defaultTestLoader
    suite = loader.discover(".")
    suite.addTests(loader.loadTestsFromNames([
        "rc_port_audit." + name for name in (
            "reducer", "oracle", "incremental", "inc_neon", "filter_neon", "filter_opus", "exact_ac", "multiport", "ac_bound", "ac_reduce"
        )
    ] + ["tree_opt"]))
    result = unittest.TextTestRunner().run(suite)
    raise SystemExit(int(not result.wasSuccessful() or bool(args.require_spef and result.skipped)))
