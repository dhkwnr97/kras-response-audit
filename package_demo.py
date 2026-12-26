"""Build deterministic archives and run notebook cells in a fresh directory."""
import hashlib
import json
import random
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIST = ROOT / "release"


def notebook():
    code = (ROOT/"replay.py").read_text().split('if __name__')[0]
    cells = [
        ("markdown", "# KRAS Response Audit | Rank replay\nRun all cells. This self-contained notebook uses fixed ranks and binary labels. It does not reprocess RNA or estimate patient benefit."),
        ("code", code),
        ("code", 'rows = json.loads(' + repr((ROOT/"work/replay.json").read_text()) + ')\nresult = evaluate(rows)\nprint(json.dumps(result, indent=2))'),
        ("markdown", "## Stress test\nCompare the original budget with a re-ranked pool that excludes common essentials. The matched distribution describes a random reference, not a test of the two rankings."),
        ("code", '''for key in ["all_10", "all_20", "all_50", "nonessential_20"]:
    scores = result[key]
    print(key, "activity", scores["activity"], "RNA", scores["expression"], "difference (pp)", scores["gain_pp"])
assert result == ''' + repr(json.loads((ROOT/"data/reference.json").read_text()))),
        ("markdown", "The activity rule failed its adoption threshold. The selected FOSL1 program had only two concordant repressed genes. The prespecified marker is undefined. See the source register for attribution and scope.")]
    nb = dict(nbformat=4, nbformat_minor=5, metadata={"kernelspec":dict(name="python3",
        display_name="Python 3",language="python")},cells=[])
    for i,(kind,source) in enumerate(cells):
        cell = dict(cell_type=kind,id=f"step-{i}",metadata={},source=source.splitlines(True))
        if kind=="code":
            cell.update(execution_count=None,outputs=[])
        nb["cells"].append(cell)
    return json.dumps(nb, indent=1).encode()


def run():
    DIST.mkdir(exist_ok=True)
    rng = random.Random(42)
    perm = rng.sample(range(1,121),120)
    fake = [dict(activity=i,expression=p,hit=int(i%11==0),essential=int(i%8==0),
                 control=0,stratum=i%9) for i,p in enumerate(perm,1)]
    (ROOT/"data/synthetic.json").write_text(json.dumps(fake,indent=1)+"\n")
    files = {p:(ROOT/p).read_bytes() for p in ["replay.py","data/reference.json","data/raw_manifest.csv",
                                                "docs/v4/01_PROTOCOL.md","SOURCES.md","SECONDARY_DATA.md"]}
    files["replay.json"]=(ROOT/"work/replay.json").read_bytes()
    files["KRAS_Response_Audit.ipynb"]=notebook()
    files["README.md"]=b"""# KRAS Response Audit 1.0\n\nOpen KRAS_Response_Audit.ipynb and run all cells, or run python replay.py replay.json. No package installation is required. Verify checksums before use. See SOURCES.md and SECONDARY_DATA.md for attribution.\n\nEach row contains two ordinal ranks, a binary sensitization indicator, two exclusion flags and a joint matching stratum. Rows represent eligible H358 regulators. This replays the comparative decision only. The continuous measurements, identifiers and raw matrices are omitted. Review reuse terms before redistribution.\n"""
    files["SHA256SUMS"]= "".join(f"{hashlib.sha256(v).hexdigest()}  {k}\n" for k,v in files.items()).encode()
    archive = DIST/"kras-rank-replay-1.0.zip"
    with zipfile.ZipFile(archive,"w") as z:
        for name, content in files.items():
            z.writestr(zipfile.ZipInfo(name),content,compress_type=zipfile.ZIP_DEFLATED)
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(archive) as z:
            z.extractall(tmp)
        path=Path(tmp)
        for name,value in files.items():
            if (path/name).read_bytes()!=value:
                raise ValueError(name)
        output=subprocess.check_output([sys.executable,"-I","-S","replay.py","replay.json"],cwd=tmp)
        if json.loads(output)!=json.loads(files["data/reference.json"]):
            raise ValueError("Replay mismatch")
        nb=json.loads(files["KRAS_Response_Audit.ipynb"])
        script="\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"]=="code")
        subprocess.run([sys.executable,"-I","-S","-c",script],cwd=tmp,check=True,stdout=subprocess.DEVNULL)
    (DIST/"KRAS_Response_Audit.ipynb").write_bytes(files["KRAS_Response_Audit.ipynb"])
    print("Archive and notebook replay passed.")


if __name__ == "__main__":
    run()
