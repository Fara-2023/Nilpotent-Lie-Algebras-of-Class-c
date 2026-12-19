"""Offline verification of the distributed LieClass records (Python standard library)."""
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
LATEST = RESULTS / "latest"

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def rows(name):
    with (LATEST / f"{name}.csv").open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))

def main():
    manifest = (RESULTS / "SHA256SUMS.txt").read_bytes()
    expected = dict((p, h) for h, p in (line.split("  ", 1) for line in manifest.decode().splitlines()))
    with ZipFile(RESULTS / "LieClass_runs_results.zip") as archive:
        prefix = "LieClass_runs/"
        require(archive.read(prefix + "SHA256SUMS.txt") == manifest, "Manifest copies differ")
        require(set(archive.namelist()) == {prefix + p for p in expected} | {prefix + "SHA256SUMS.txt"}, "Archive membership differs")
        for path, digest in expected.items():
            require(sha(archive.read(prefix + path)) == digest, f"Hash mismatch: {path}")
            if path.startswith("latest/") or path in ("environment.json", "run_settings.json", "environment_probe.log"):
                require((RESULTS / path).read_bytes() == archive.read(prefix + path), f"Extracted file mismatch: {path}")
        require(archive.read(prefix + "gap_library.g") == (ROOT / "src/gap_library.g").read_bytes(), "GAP source mismatch")
        jobs = rows("status")
        require(len(jobs) == len({j["unit"] for j in jobs}) == 192, "Unexpected job count")
        for job in jobs:
            d = prefix + "units/" + job["unit"] + "/"
            metadata = json.loads(archive.read(d + "validated.json"))
            require(job["status"] == "complete" and job["sha256_signature"] == metadata["signature"], "Job validation mismatch")
            require(sha(archive.read(d + "program.g")) == metadata["source_sha256"], "Job source hash mismatch")
            require(sha(archive.read(d + "result.log")) == metadata["log_sha256"], "Job log hash mismatch")
            require(json.loads(archive.read(d + "configuration.json")) == metadata["config"], "Job configuration mismatch")
    summary = json.loads((LATEST / "summary.json").read_text())
    require(summary["gap_library_sha256"] == sha((ROOT / "src/gap_library.g").read_bytes()), "Summary source hash mismatch")
    for k, count in summary["rows"].items():
        require(len(rows("MAP8" if k == "map8" else k)) == count, f"Summary row count differs: {k}")
    require(summary["validated_jobs"] == summary["planned_jobs"] == 192 and summary["all_jobs_validated"], "Summary validation mismatch")
    models = rows("models")
    require(len(models) == 2260 and all(r["multiplier"] == r["expected_multiplier"] and int(r["multiplier"]) <= int(r["family_bound"]) for r in models), "Multiplier record mismatch")
    witnesses = rows("witnesses")
    require(len(witnesses) == 1390 and all(int(r["dim_Zt"]) == int(r["t"]) * (int(r["h"]) + 1) and int(r["dim_E"]) - int(r["dim_Zt"]) == int(r["dim_quotient"]) == int(r["c"]) + int(r["family"]) + int(r["h"]) for r in witnesses), "Witness dimension mismatch")
    comparisons = rows("higher_direct_vs_sparse")
    require(len(comparisons) == 561 and all(r["agree"] == "true" for r in comparisons), "Higher epicenter comparison mismatch")
    require(len(rows("ordinary_higher_crosscheck")) == 177 and all(r["agree"] == "true" for r in rows("ordinary_higher_crosscheck")), "Ordinary epicenter mismatch")
    inv = {(int(r["characteristic"]), int(r["n"]), int(r["c"]), r["catalogue_id"]): r for r in rows("catalogue_invariants")}
    require(len(inv) == 177, "Catalogue count mismatch")
    maps = rows("MAP8")
    require(len(maps) == 108, "Map count mismatch")
    for r in maps:
        target = inv[(2, 8, int(r["class"]), r["id"])]
        dst = relations(target["structure_constants"], 8)
        src = relations(r["source_brackets"], 8)
        M = [list(map(int, q.split(","))) for q in r["matrix_rows"].split(";")]
        require(len(M) == 8 and all(len(row) == 8 and set(row) <= {0, 1} for row in M), "Invalid matrix dimensions")
        require(rank(M) == 8, f"Singular matrix: {r['id']}")
        for i in range(8):
            for j in range(i + 1, 8):
                left = [sum(src[i][j][a] * M[a][k] for a in range(8)) % 2 for k in range(8)]
                right = [sum(M[i][a] * M[j][b] * dst[a][b][k] for a in range(8) for b in range(8)) % 2 for k in range(8)]
                require(left == right, f"Bracket mismatch: {r['id']}, {i}, {j}")
    print(f"PASS: {len(expected)} archive hashes; 192 job records; 177 catalogue entries; 2260 model records; 1390 witness records; 561 paired comparisons; 108 explicit GF(2) maps.")
    print("Archived records verified. This is not a new GAP run.")

def relations(s, n):
    b = [[[0]*n for _ in range(n)] for _ in range(n)]
    for q in s.split(";"):
        i, j, k, v = map(int, q.split(","))
        b[i-1][j-1][k-1] = b[j-1][i-1][k-1] = v % 2
    return b

def rank(matrix):
    pivots = {}
    for row in matrix:
        v = sum(x << i for i, x in enumerate(row))
        while v:
            k = v.bit_length() - 1
            if k in pivots:
                v ^= pivots[k]
            else:
                pivots[k] = v
                break
    return len(pivots)

if __name__ == "__main__":
    main()
