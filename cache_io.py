"""Materialize narrow intermediate tables with content-based invalidation."""
import json
import os
from pathlib import Path
import time
import pandas as pd
from discovery import OUT, sha


def cached(name, sources, builder):
    start = time.perf_counter()
    folder = OUT / "cache"
    folder.mkdir(parents=True, exist_ok=True)
    table = folder / (name + ".parquet")
    meta = table.with_suffix(".json")
    key = [sha(p) for p in [*sources, Path(__file__)]]
    state = json.loads(meta.read_text()) if meta.exists() else {}
    reuse = (os.environ.get("KRA_REBUILD") != "1" and state.get("inputs") == key
             and table.exists() and state["output"] == sha(table))
    if not reuse:
        frame = builder()
        frame.to_parquet(table, engine="pyarrow", compression="zstd", index=True)
        pd.testing.assert_frame_equal(frame, pd.read_parquet(table), check_exact=True, check_dtype=False)
        meta.write_text(json.dumps(dict(inputs=key, output=sha(table))))
    result = pd.read_parquet(table)
    print(name, "reused" if reuse else "built", round(time.perf_counter()-start,3), "seconds")
    return result

