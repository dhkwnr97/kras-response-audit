"""Rebuild the private study and the compact replay from verified local files."""
import subprocess
import sys
from pathlib import Path

if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    for stage in ("-m unittest", "audit.py", "inventory.py", "verify_secondary.py",
                  "discovery.py", "benchmark.py", "followup.py", "sql_audit.py", "report.py", "package_demo.py"):
        print("Running", stage, flush=True)
        subprocess.run([sys.executable, *stage.split()], cwd=root, check=True)

