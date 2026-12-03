#!/usr/bin/env python3
"""
scrubdb_hf.py - package, upload and restore the scrub database via a Hugging Face dataset repo.

Subcommands
  pack     Stage everything into sharded archives + a manifest (this folder IS the repo layout)
  upload   Create the dataset repo if needed and upload the staging folder (resumable)
  update   Replace only the metagenomes of an existing release (genomes/RocksDB kept), new tag
  pull     Download from HF, then run `restore` (--cleanup: download/verify/unpack/delete per archive)
  restore  Verify checksums and unpack into --dest

Repo / staging layout
  MANIFEST.json                               layout used by `restore`
  README.md                                   dataset card (written once, edit freely)
  manifest/checksums.sha256                   sha256sum-compatible, paths relative to repo root
  manifest/<section>.tsv                      name, size, shard (genomes, metagenomes)
  genomes/genomes.NNN.tar                     all files of one genome folder, sharded
  metagenomes/metagenomes.NNN.tar.zst         all *.kmdb entries of one folder, sharded
  rocksdb/<name>.tar.zst.part-NNN             sourmash RocksDB, compressed and split

Restored layout (--dest)
  genomes/  metagenomes/  <rocksdb name>/
  genomes_to_scrub_full.txt    absolute path of every entry in genomes/, one per line
  metagenomes_to_scrub.txt     absolute path of every entry in metagenomes/, one per line

The RocksDB is archived by its contents (not its directory name), so --rocksdb-name only decides
the directory name it gets on restore.
"""
import argparse
import datetime
import fnmatch
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

FORMAT_VERSION = 4
SECTIONS = ("genomes", "metagenomes")
LIST_FILES = {"genomes": "genomes_to_scrub_full.txt", "metagenomes": "metagenomes_to_scrub.txt"}
ROCKSDB_EXCLUDES = ("LOCK", "LOG", "LOG.old.*")
COMPRESSED_EXTS = (".gz", ".bz2", ".xz", ".zst")

CODECS = {
    "none": {"ext": ".tar", "comp": "cat", "decomp": "cat", "level": 0},
    "zstd": {"ext": ".tar.zst", "comp": "zstd -q -T{threads} -{level}", "decomp": "zstd -dc -q", "level": 3},
    "pigz": {"ext": ".tar.gz", "comp": "pigz -p {threads} -{level}", "decomp": "pigz -dc", "level": 6},
    "gzip": {"ext": ".tar.gz", "comp": "gzip -{level}", "decomp": "gzip -dc", "level": 6},
}

q = shlex.quote


# ----------------------------------------------------------------------------- helpers

def log(msg):
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}", file=sys.stderr, flush=True)


def die(msg):
    log(f"ERROR: {msg}")
    sys.exit(1)


def run(cmd):
    """Run a shell pipeline; fail if any stage fails."""
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def sha256(path, bufsize=16 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(bufsize), b""):
            h.update(chunk)
    return h.hexdigest()


def pick_codec(requested, fallback_order=("zstd", "pigz", "gzip")):
    order = [requested] if requested else list(fallback_order)
    for name in order:
        if shutil.which(CODECS[name]["comp"].split()[0]):
            return name
    die(f"no compressor found (tried {order}); `conda install -c conda-forge zstd`")


def entry_size(p):
    """Size of a file, or total size of all files under a directory (symlinks followed)."""
    p = Path(p)
    if p.is_dir():
        return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
    return p.stat().st_size


def write_tsv(path, header, rows):
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def read_tsv(path):
    with open(path) as f:
        f.readline()
        return [line.rstrip("\n").split("\t") for line in f if line.strip()]


def make_shards(sizes, target_bytes):
    shards, cur, cur_size = [], [], 0
    for n in sorted(sizes):
        if cur and cur_size + sizes[n] > target_bytes:
            shards.append(cur)
            cur, cur_size = [], 0
        cur.append(n)
        cur_size += sizes[n]
    if cur:
        shards.append(cur)
    return shards


# ----------------------------------------------------------------------------- pack

def scan_entries(section, d, pattern, dirs_ok, workers):
    """name -> size for the entries of d matching pattern (symlinks followed).
    Directories are summed recursively if dirs_ok, otherwise skipped.
    Stats run in a thread pool, which is much faster on network file systems (GPFS)."""
    d = Path(d)
    if not d.is_dir():
        die(f"missing directory: {d}")
    log(f"Listing {section}: {d} ({pattern})")
    names = sorted(p.name for p in d.glob(pattern))
    if not names:
        die(f"no '{pattern}' entries in {d}")
    log(f"  {len(names)} entries found, reading sizes with {workers} threads")

    def size_of(n):
        p = d / n
        if not p.exists():
            return n, "broken"
        if p.is_dir():
            if not dirs_ok:
                return n, "dir"
            return n, sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
        return n, p.stat().st_size

    sizes, broken, skipped = {}, [], []
    step = max(1000, len(names) // 20)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for k, (n, sz) in enumerate(ex.map(size_of, names), 1):
            if sz == "broken":
                broken.append(n)
            elif sz == "dir":
                skipped.append(n)
            else:
                sizes[n] = sz
            if k % step == 0 or k == len(names):
                log(f"  {section}: {k}/{len(names)} sized")
    if broken:
        die(f"{len(broken)} broken symlinks in {d}, e.g. {broken[:3]}")
    if skipped:
        log(f"  skipped {len(skipped)} subdirectories, e.g. {skipped[:3]}")
    if not sizes:
        die(f"no usable entries in {d}")
    log(f"  {section}: {len(sizes)} entries, {sum(sizes.values()) / 1024 ** 3:.1f} GiB")
    return sizes


def pack_shard(src_dir, names, out, staging, codec, threads):
    """tar (dereferencing symlinks) + optional compression of one shard. Resumable via a state file."""
    rel = out.relative_to(staging)
    state = staging / ".state" / (str(rel) + ".json")
    list_hash = hashlib.sha256(("\0".join(names) + "\0" + str(src_dir)).encode()).hexdigest()
    if out.exists() and state.exists():
        st = json.loads(state.read_text())
        if st.get("list_hash") == list_hash:
            return str(rel), st["sha256"], "reused"

    state.parent.mkdir(parents=True, exist_ok=True)
    filelist = Path(str(out) + ".filelist")
    tmp = Path(str(out) + ".tmp")
    filelist.write_bytes(b"\0".join(n.encode() for n in names) + b"\0")
    comp = codec["comp"].format(threads=threads, level=codec["level"])
    run(f"tar -c -h -f - -C {q(str(src_dir))} --null -T {q(str(filelist))} | {comp} > {q(str(tmp))}")
    tmp.rename(out)
    filelist.unlink()
    digest = sha256(out)
    state.write_text(json.dumps({"list_hash": list_hash, "sha256": digest}))
    return str(rel), digest, "built"


def pack_section(section, src_dir, sizes, staging, codec_name, shard_bytes, threads, jobs):
    codec = CODECS[codec_name]
    shards = make_shards(sizes, shard_bytes)
    log(f"Packing {section}: {len(shards)} shard(s) of ~{shard_bytes / 1024 ** 3:.0f} GiB, "
        f"codec={codec_name}, {jobs} in parallel (first progress line appears when a shard finishes)")

    outdir = staging / section
    outdir.mkdir(parents=True, exist_ok=True)
    paths = [outdir / f"{section}.{i:03d}{codec['ext']}" for i in range(len(shards))]
    for old in outdir.iterdir():          # drop shards left over from an earlier, different layout
        if old not in paths:
            old.unlink()

    threads_per_job = max(1, threads // jobs)
    checksums = {}
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(pack_shard, src_dir, n, o, staging, codec, threads_per_job)
                for n, o in zip(shards, paths)]
        for k, f in enumerate(as_completed(futs), 1):
            rel, digest, status = f.result()
            checksums[rel] = digest
            log(f"    [{k}/{len(paths)}] {rel} ({status})")

    rows = [(n, sizes[n], paths[i].name) for i, ns in enumerate(shards) for n in ns]
    write_tsv(staging / "manifest" / f"{section}.tsv", ["name", "size", "shard"], rows)
    info = {"codec": codec_name, "count": len(sizes),
            "shards": [str(p.relative_to(staging)) for p in paths]}
    return info, checksums


def pack_rocksdb(rdb, name, staging, codec_name, threads, part_bytes):
    """Archive the *contents* of the RocksDB dir, so the restored dir name is free to choose."""
    codec = CODECS[codec_name]
    outdir = staging / "rocksdb"
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = outdir / f"{name}{codec['ext']}.part-"
    state = staging / ".state" / "rocksdb.json"
    if state.exists():
        st = json.loads(state.read_text())
        if (st.get("source") == str(rdb) and st.get("name") == name and st.get("codec") == codec_name
                and all((staging / p).exists() for p in st["parts"])):
            log("  rocksdb: reusing existing parts")
            return st
    for old in outdir.iterdir():
        old.unlink()
    excl = " ".join(f"--exclude={q(x)}" for x in ROCKSDB_EXCLUDES)
    comp = codec["comp"].format(threads=threads, level=codec["level"])
    run(f"tar -c -f - -C {q(str(rdb))} {excl} . | {comp} "
        f"| split -a 3 -d -b {part_bytes} - {q(str(prefix))}")
    parts = sorted(outdir.glob(f"{name}{codec['ext']}.part-*"))
    st = {
        "source": str(rdb),     # kept in the local .state/ folder only (never uploaded)
        "name": name,
        "codec": codec_name,
        "parts": [str(p.relative_to(staging)) for p in parts],
        "sha256": {str(p.relative_to(staging)): sha256(p) for p in parts},
    }
    state.parent.mkdir(parents=True, exist_ok=True)
    state.write_text(json.dumps(st))
    log(f"  rocksdb: {len(parts)} part(s), restored as '{name}/'")
    return st


def cmd_pack(a):
    staging = Path(a.staging).resolve()
    shard_bytes = int(a.shard_gb * 1024 ** 3)
    srcs = {
        "genomes": Path(a.genomes_dir).resolve() if a.genomes_dir else None,
        "metagenomes": Path(a.metagenomes_dir).resolve() if a.metagenomes_dir else None,
    }
    rdb = Path(a.rocksdb).resolve() if a.rocksdb else None
    if not any([*srcs.values(), rdb]):
        die("nothing to pack: give at least one of --genomes-dir, --metagenomes-dir, --rocksdb")
    for src in filter(None, [*srcs.values(), rdb]):
        if staging == src or src in staging.parents or staging in src.parents:
            die(f"--staging {staging} overlaps the source {src}; use a separate folder (e.g. scratch)")
    if rdb and not (rdb / "CURRENT").exists():
        die(f"{rdb} does not look like a RocksDB directory (no CURRENT file)")
    rdb_name = a.rocksdb_name or (rdb.name if rdb else None)

    log(f"Staging into {staging}")
    names = {}     # section -> {name: size}
    if srcs["genomes"]:
        names["genomes"] = scan_entries("genomes", srcs["genomes"], "*", False, a.scan_workers)
    if srcs["metagenomes"]:
        names["metagenomes"] = scan_entries("metagenomes", srcs["metagenomes"], a.metagenome_pattern,
                                            True, a.scan_workers)

    codecs = {}
    if "genomes" in names:     # genomes are normally already gzipped -> plain tar
        g = names["genomes"]
        n_comp = sum(n.endswith(COMPRESSED_EXTS) for n in g)
        codecs["genomes"] = pick_codec(a.genome_codec) if a.genome_codec else (
            "none" if n_comp > len(g) / 2 else pick_codec(None))
    if "metagenomes" in names:
        codecs["metagenomes"] = pick_codec(a.metagenome_codec)
    rdb_codec = pick_codec(a.rocksdb_codec) if rdb else None

    if a.dry_run:
        for s, ns in names.items():
            log(f"  {s}: {len(ns)} entries from {srcs[s]}, codec {codecs[s]}, e.g. {sorted(ns)[:3]}")
        if rdb:
            log(f"  rocksdb: {rdb} -> '{rdb_name}' (codec {rdb_codec})")
        log("Dry run - nothing written.")
        return

    (staging / "manifest").mkdir(parents=True, exist_ok=True)
    checksums, sections = {}, {}
    for s, ns in names.items():
        sections[s], cs = pack_section(s, srcs[s], ns, staging, codecs[s], shard_bytes, a.threads, a.jobs)
        checksums.update(cs)

    rdb_info = None
    if rdb:
        log(f"Packing RocksDB {rdb} with {rdb_codec} (make sure nothing is writing to it)")
        st = pack_rocksdb(rdb, rdb_name, staging, rdb_codec, a.threads, int(a.part_gb * 1024 ** 3))
        checksums.update(st["sha256"])
        rdb_info = {"name": st["name"], "codec": st["codec"], "parts": st["parts"]}

    with open(staging / "manifest" / "checksums.sha256", "w") as f:
        for rel in sorted(checksums):
            f.write(f"{checksums[rel]}  {rel}\n")

    manifest = {
        "format_version": FORMAT_VERSION,
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "sections": sections,
        "rocksdb": rdb_info,
    }
    (staging / "MANIFEST.json").write_text(json.dumps(manifest, indent=2))

    readme = staging / "README.md"
    if not readme.exists():
        readme.write_text(README_TEMPLATE)
    log(f"Staging complete: {staging}")


README_TEMPLATE = """---
license: other
tags: [metagenomics, bacterial-genomes, strain-detection]
---

# Scrub database

- `genomes/`: reference genomes (sharded tar archives of .fna.gz files)
- `metagenomes/`: k-mer databases (*.kmdb), sharded archives
- `rocksdb/`: sourmash RocksDB index (split archive)

Restore with `python scrubdb_hf.py pull --repo <user>/<repo> --download-dir <dl> --dest <dir>`.
See `MANIFEST.json` for the machine-readable layout.
"""


# ----------------------------------------------------------------------------- upload

def cmd_upload(a):
    from huggingface_hub import HfApi

    staging = Path(a.staging).resolve()
    if not (staging / "MANIFEST.json").exists():
        die(f"{staging}/MANIFEST.json not found - run `pack` first")
    api = HfApi()
    log(f"Logged in as: {api.whoami()['name']}")
    url = api.create_repo(a.repo, repo_type="dataset", private=not a.public, exist_ok=True)
    log(f"Repo: {url}")
    ignore = [".state/*", ".state/**", ".cache/**", "*.tmp", "*.filelist"]
    if hasattr(api, "upload_large_folder"):
        # huggingface_hub < 2.0: dedicated resumable uploader
        api.upload_large_folder(repo_id=a.repo, folder_path=staging, repo_type="dataset",
                                ignore_patterns=ignore, num_workers=a.workers)
    else:
        # huggingface_hub >= 2.0: upload_folder is resumable (rerun the same command) and
        # splits big folders into several commits by itself
        api.upload_folder(repo_id=a.repo, folder_path=staging, repo_type="dataset",
                          ignore_patterns=ignore,
                          commit_message=f"Upload {a.tag}" if a.tag else "Upload scrub DB")
    if a.tag:
        api.create_tag(a.repo, tag=a.tag, repo_type="dataset", exist_ok=True)
        log(f"Tagged revision as {a.tag}")
    log("Upload finished.")


# ----------------------------------------------------------------------------- update

def _upload_staging(api, repo, staging, workers, message):
    ignore = [".state/*", ".state/**", ".cache/**", "*.tmp", "*.filelist"]
    if hasattr(api, "upload_large_folder"):
        api.upload_large_folder(repo_id=repo, folder_path=staging, repo_type="dataset",
                                ignore_patterns=ignore, num_workers=workers)
    else:
        api.upload_folder(repo_id=repo, folder_path=staging, repo_type="dataset",
                          ignore_patterns=ignore, commit_message=message)


def cmd_update(a):
    """Replace only the metagenomes section of an existing release; genomes + RocksDB stay as they are
    on HF (not re-packed, not re-uploaded). The new MANIFEST/checksums are the base release's entries
    with the metagenome entries swapped out."""
    from huggingface_hub import HfApi, hf_hub_download, CommitOperationDelete

    staging = Path(a.staging).resolve()
    src = Path(a.metagenomes_dir).resolve()
    if staging == src or src in staging.parents or staging in src.parents:
        die(f"--staging {staging} overlaps the source {src}; use a separate folder (e.g. scratch)")
    for leftover in ("genomes", "rocksdb"):
        if (staging / leftover).exists():
            die(f"{staging / leftover} exists - use a fresh staging folder for `update` "
                f"(everything in it gets uploaded)")
    (staging / "manifest").mkdir(parents=True, exist_ok=True)

    # 1. base release manifest
    log(f"Reading base manifest {a.repo}@{a.base_revision}")
    base = {rel: Path(hf_hub_download(a.repo, rel, repo_type="dataset", revision=a.base_revision)).read_text()
            for rel in ("MANIFEST.json", "manifest/checksums.sha256")}
    man = json.loads(base["MANIFEST.json"])
    if man["format_version"] != FORMAT_VERSION:
        die(f"base release has format_version {man['format_version']}, script expects {FORMAT_VERSION}")
    old_meta = man["sections"].get("metagenomes")
    log(f"  base: " + ", ".join(f"{s}={i['count']}" for s, i in man["sections"].items())
        + (f", rocksdb={man['rocksdb']['name']}" if man.get("rocksdb") else ""))

    # 2. pack the new metagenomes
    sizes = scan_entries("metagenomes", src, a.metagenome_pattern, True, a.scan_workers)
    codec = pick_codec(a.metagenome_codec)
    if a.dry_run:
        log(f"  would replace {old_meta['count'] if old_meta else 0} metagenomes with {len(sizes)} "
            f"(codec {codec}), e.g. {sorted(sizes)[:3]}")
        log("Dry run - nothing written.")
        return
    info, cs = pack_section("metagenomes", src, sizes, staging, codec,
                            int(a.shard_gb * 1024 ** 3), a.threads, a.jobs)

    # 3. merge manifest + checksums (base entries minus old metagenomes, plus new metagenomes)
    sums = {}
    for line in base["manifest/checksums.sha256"].splitlines():
        if line.strip():
            h, rel = line.split(None, 1)
            if not rel.strip().startswith("metagenomes/"):
                sums[rel.strip()] = h
    sums.update(cs)
    with open(staging / "manifest" / "checksums.sha256", "w") as f:
        for rel in sorted(sums):
            f.write(f"{sums[rel]}  {rel}\n")
    if a.list_pattern:
        info["list_pattern"] = a.list_pattern
        n_listed = sum(fnmatch.fnmatch(n, a.list_pattern) for n in sizes)
        if not n_listed:
            die(f"--list-pattern {a.list_pattern!r} matches none of the packed entries")
        log(f"  {n_listed} of {len(sizes)} entries go into {LIST_FILES['metagenomes']} ({a.list_pattern})")
    man["sections"]["metagenomes"] = info
    man["created"] = datetime.datetime.now().isoformat(timespec="seconds")
    man["updated"] = {"base_revision": a.base_revision, "replaced_sections": ["metagenomes"]}
    (staging / "MANIFEST.json").write_text(json.dumps(man, indent=2))
    log(f"Staging complete: {staging} ({info['count']} metagenomes in {len(info['shards'])} shard(s))")
    if a.no_upload:
        log("--no-upload: stopping here; rerun without it to upload (packed shards are reused)")
        return

    # 4. upload new metagenome shards + manifest files
    api = HfApi()
    log(f"Logged in as: {api.whoami()['name']}")
    _upload_staging(api, a.repo, staging, a.workers, f"Update metagenomes ({a.tag})")

    # 5. remove metagenome shards of the old release that the new manifest no longer lists
    keep = set(info["shards"])
    stale = [f for f in api.list_repo_files(a.repo, repo_type="dataset")
             if f.startswith("metagenomes/") and f not in keep]
    if stale:
        log(f"Deleting {len(stale)} stale metagenome shard(s) from main")
        api.create_commit(a.repo, repo_type="dataset",
                          operations=[CommitOperationDelete(path_in_repo=f) for f in stale],
                          commit_message=f"Remove old metagenome shards ({a.tag})")

    # 6. everything the new manifest needs must be on main before tagging
    remote = set(api.list_repo_files(a.repo, repo_type="dataset"))
    need = {"MANIFEST.json", "manifest/checksums.sha256"} | set(sums)
    need |= {f"manifest/{s}.tsv" for s in man["sections"]}
    missing = sorted(need - remote)
    if missing:
        die(f"{len(missing)} file(s) missing on main, not tagging; e.g. {missing[:5]} "
            f"(rerun the same command to resume)")

    api.create_tag(a.repo, tag=a.tag, repo_type="dataset",
                   tag_message=f"metagenomes replaced; genomes + RocksDB unchanged from {a.base_revision}")
    log(f"Tagged main as {a.tag}; {a.base_revision} still points at the previous release")


# ----------------------------------------------------------------------------- pull / restore

def mark_path(marks, rel):
    return marks / (rel.replace("/", "__") + ".ok")


def wanted(a):
    """Which parts the user asked for."""
    return {
        "genomes": not a.no_genomes,
        "metagenomes": not a.no_metagenomes,
        "rocksdb": not a.no_rocksdb,
    }


def cmd_pull(a):
    from huggingface_hub import snapshot_download

    if a.cleanup:
        pull_streaming(a)
        cmd_restore(a)          # everything is already unpacked: only verifies sizes + writes path lists
        return
    w = wanted(a)
    allow = ["MANIFEST.json", "README.md", "manifest/*"] + [f"{k}/*" for k, v in w.items() if v]
    log(f"Downloading {a.repo}@{a.revision or 'main'} -> {a.download_dir}")
    snapshot_download(
        repo_id=a.repo,
        repo_type="dataset",
        revision=a.revision,
        local_dir=a.download_dir,
        allow_patterns=allow,
        max_workers=a.workers,
    )
    cmd_restore(a)


def pull_streaming(a):
    """Low-disk pull: per archive download -> sha256 -> unpack -> delete.
    Peak extra space is about --jobs shards (or one RocksDB part), not the whole release."""
    from huggingface_hub import hf_hub_download, snapshot_download

    dl = Path(a.download_dir).resolve()
    dest = Path(a.dest).resolve()
    log(f"Low-disk pull of {a.repo}@{a.revision or 'main'}: archives are deleted right after unpacking")
    snapshot_download(repo_id=a.repo, repo_type="dataset", revision=a.revision, local_dir=dl,
                      allow_patterns=["MANIFEST.json", "README.md", "manifest/*"])
    man = json.loads((dl / "MANIFEST.json").read_text())
    if man["format_version"] != FORMAT_VERSION:
        die(f"unsupported format_version {man['format_version']} (script expects {FORMAT_VERSION})")
    w = wanted(a)
    sections = {s: info for s, info in man["sections"].items() if w[s]}
    rdb = man["rocksdb"] if w["rocksdb"] else None
    rdb_name = a.rocksdb_name or (rdb["name"] if rdb else None)
    for cname in {i["codec"] for i in sections.values()} | ({rdb["codec"]} if rdb else set()):
        tool = CODECS[cname]["decomp"].split()[0]
        if not shutil.which(tool):
            die(f"`{tool}` is required to unpack this repo")

    sums = {}
    for line in (dl / "manifest" / "checksums.sha256").read_text().splitlines():
        if line.strip():
            h, rel = line.split(None, 1)
            sums[rel.strip()] = h
    marks = dest / ".restore_state"
    marks.mkdir(parents=True, exist_ok=True)

    def fetch(rel):
        p = Path(hf_hub_download(a.repo, rel, repo_type="dataset", revision=a.revision, local_dir=dl))
        if not a.skip_verify and sha256(p) != sums.get(rel):
            p.unlink(missing_ok=True)
            die(f"checksum mismatch: {rel} (deleted; rerun to download it again)")
        return p

    for s, info in sections.items():
        decomp = CODECS[info["codec"]]["decomp"]
        target = dest / s
        target.mkdir(parents=True, exist_ok=True)

        def one(rel, decomp=decomp, target=target):
            if mark_path(marks, rel).exists():
                return rel, "already unpacked"
            p = fetch(rel)
            run(f"{decomp} {q(str(p))} | tar -x --no-same-owner -f - -C {q(str(target))}")
            mark_path(marks, rel).touch()
            p.unlink()
            return rel, "verified, unpacked, archive removed"

        log(f"{s}: {len(info['shards'])} shard(s), {a.jobs} at a time")
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            futs = [ex.submit(one, r) for r in info["shards"]]
            for k, f in enumerate(as_completed(futs), 1):
                rel, status = f.result()
                log(f"  [{k}/{len(info['shards'])}] {rel} ({status})")

    if rdb:
        rtarget = (Path(a.rocksdb_dest).resolve() if a.rocksdb_dest else dest) / rdb_name
        mark = marks / "rocksdb.ok"
        if mark.exists() and rtarget.exists():
            log(f"RocksDB already unpacked at {rtarget}")
            return
        if rtarget.exists():
            if not a.force:
                die(f"{rtarget} exists (maybe from an interrupted run); use --force to overwrite")
            shutil.rmtree(rtarget)
        rtarget.mkdir(parents=True)
        log(f"RocksDB: streaming {len(rdb['parts'])} part(s) into {rtarget}, one part on disk at a time")
        proc = subprocess.Popen(["bash", "-o", "pipefail", "-c",
                                 f"{CODECS[rdb['codec']]['decomp']} | "
                                 f"tar -x --no-same-owner -f - -C {q(str(rtarget))}"],
                                stdin=subprocess.PIPE)
        try:
            for k, rel in enumerate(rdb["parts"], 1):
                p = fetch(rel)
                with open(p, "rb") as f:
                    shutil.copyfileobj(f, proc.stdin, 16 << 20)
                p.unlink()
                log(f"  [{k}/{len(rdb['parts'])}] {rel} (verified, unpacked, removed)")
            proc.stdin.close()
        except BrokenPipeError:
            pass
        except BaseException:
            proc.kill()
            raise
        if proc.wait() != 0:
            die("RocksDB unpack failed; rerun with --force to start the RocksDB over")
        mark.touch()


def cmd_restore(a):
    dl = Path(a.download_dir).resolve()
    dest = Path(a.dest).resolve()
    man = json.loads((dl / "MANIFEST.json").read_text())
    if man["format_version"] != FORMAT_VERSION:
        die(f"unsupported format_version {man['format_version']} (script expects {FORMAT_VERSION})")
    w = wanted(a)
    sections = {s: info for s, info in man["sections"].items() if w[s]}
    rdb = man["rocksdb"] if w["rocksdb"] else None
    rdb_name = a.rocksdb_name or (rdb["name"] if rdb else None)

    marks = dest / ".restore_state"          # tied to the destination, not the download dir
    marks.mkdir(parents=True, exist_ok=True)

    def mark_of(rel):
        return mark_path(marks, rel)

    rdb_done = rdb is not None and (marks / "rocksdb.ok").exists()

    for cname in {i["codec"] for i in sections.values()} | ({rdb["codec"]} if rdb else set()):
        tool = CODECS[cname]["decomp"].split()[0]
        if not shutil.which(tool):
            die(f"`{tool}` is required to unpack this repo")

    present = [p for i in sections.values() for p in i["shards"]]
    present += rdb["parts"] if rdb else []
    done = {p for i in sections.values() for p in i["shards"] if mark_of(p).exists()}
    if rdb_done:
        done |= set(rdb["parts"])
    missing = [p for p in present if p not in done and not (dl / p).exists()]
    if missing:
        die(f"{len(missing)} file(s) missing from {dl}, e.g. {missing[:3]}")

    # --- checksums (skipping archives already unpacked in a previous run)
    if not a.skip_verify and present:
        sums = {}
        for line in (dl / "manifest" / "checksums.sha256").read_text().splitlines():
            h, rel = line.split(None, 1)
            sums[rel.strip()] = h
        todo = [p for i in sections.values() for p in i["shards"] if not mark_of(p).exists()]
        if rdb and not (marks / "rocksdb.ok").exists():
            todo += rdb["parts"]
        log(f"Verifying sha256 of {len(todo)} file(s)")
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            for rel, h in zip(todo, ex.map(lambda p: sha256(dl / p), todo)):
                if h != sums.get(rel):
                    die(f"checksum mismatch: {rel}")
        log("  all checksums OK")

    # --- sharded sections
    for s, info in sections.items():
        decomp = CODECS[info["codec"]]["decomp"]
        target = dest / s
        target.mkdir(parents=True, exist_ok=True)

        def unpack(rel, decomp=decomp, target=target):
            if mark_of(rel).exists():
                return rel, "already unpacked"
            run(f"{decomp} {q(str(dl / rel))} | tar -x --no-same-owner -f - -C {q(str(target))}")
            mark_of(rel).touch()
            if a.cleanup:
                (dl / rel).unlink(missing_ok=True)
            return rel, "unpacked"

        log(f"Unpacking {len(info['shards'])} {s} shard(s) into {target}")
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            futs = [ex.submit(unpack, r) for r in info["shards"]]
            for k, f in enumerate(as_completed(futs), 1):
                rel, status = f.result()
                log(f"  [{k}/{len(info['shards'])}] {rel} ({status})")

    # --- rocksdb
    if rdb:
        rtarget = (Path(a.rocksdb_dest).resolve() if a.rocksdb_dest else dest) / rdb_name
        mark = marks / "rocksdb.ok"
        if mark.exists() and rtarget.exists():
            log(f"RocksDB already unpacked at {rtarget}")
        else:
            if rtarget.exists():
                if not a.force:
                    die(f"{rtarget} exists; use --force to overwrite")
                shutil.rmtree(rtarget)
            rtarget.mkdir(parents=True)
            parts = " ".join(q(str(dl / p)) for p in rdb["parts"])
            log(f"Unpacking RocksDB -> {rtarget}")
            run(f"cat {parts} | {CODECS[rdb['codec']]['decomp']} | tar -x --no-same-owner -f - -C {q(str(rtarget))}")
            mark.touch()

    # --- verify sizes of unpacked entries
    errors = 0
    for s in sections:
        for name, size, _ in read_tsv(dl / "manifest" / f"{s}.tsv"):
            p = dest / s / name
            if not p.exists() or entry_size(p) != int(size):
                errors += 1
                if errors <= 5:
                    log(f"  BAD: {p}")
    if errors:
        die(f"verification failed: {errors} problem(s)")
    log("Verified: " + ", ".join(f"{s}={i['count']}" for s, i in sections.items())
        + (f", rocksdb={rdb_name}" if rdb else ""))

    # --- path lists for the scrub step (absolute paths of the restored entries)
    for s in sections:
        out = dest / LIST_FILES[s]
        names = sorted(r[0] for r in read_tsv(dl / "manifest" / f"{s}.tsv"))
        if sections[s].get("list_pattern"):      # e.g. list only *.fasta.gz, not the side files
            names = [n for n in names if fnmatch.fnmatch(n, sections[s]["list_pattern"])]
        out.write_text("".join(f"{dest / s / n}\n" for n in names))
        log(f"Wrote {out.name} ({len(names)} paths)")

    if a.cleanup:
        for p in present:
            (dl / p).unlink(missing_ok=True)
        log("Removed downloaded archives (--cleanup)")
    log(f"Done: {dest}")


# ----------------------------------------------------------------------------- CLI

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("pack", help="stage everything into archives + manifest")
    p.add_argument("--genomes-dir", help="folder whose files go into genomes/")
    p.add_argument("--metagenomes-dir", help="folder whose *.kmdb entries go into metagenomes/")
    p.add_argument("--metagenome-pattern", default="*.kmdb", help="glob for --metagenomes-dir (default *.kmdb)")
    p.add_argument("--rocksdb", help="sourmash RocksDB directory to include")
    p.add_argument("--rocksdb-name", help="directory name the RocksDB gets on restore (default: its current name)")
    p.add_argument("--staging", required=True, help="output folder (= repo layout)")
    p.add_argument("--shard-gb", type=float, default=10, help="GiB per shard (default 10)")
    p.add_argument("--part-gb", type=float, default=10, help="GiB per RocksDB archive part (default 10)")
    p.add_argument("--genome-codec", choices=list(CODECS),
                   help="default: none if genomes are already compressed, else zstd")
    p.add_argument("--metagenome-codec", choices=list(CODECS), help="default: zstd, else pigz, else gzip")
    p.add_argument("--rocksdb-codec", choices=list(CODECS), help="default: zstd, else pigz, else gzip")
    p.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    p.add_argument("--jobs", type=int, default=4, help="shards built in parallel")
    p.add_argument("--scan-workers", type=int, default=32, help="threads for reading file sizes (default 32)")
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=cmd_pack)

    p = sub.add_parser("upload", help="upload staging folder to a HF dataset repo")
    p.add_argument("--staging", required=True)
    p.add_argument("--repo", required=True, help="e.g. yourname/scrubdb-derep-hq")
    p.add_argument("--public", action="store_true", help="create repo as public (default private)")
    p.add_argument("--tag", help="tag this upload, e.g. v2026.10")
    p.add_argument("--workers", type=int, default=8)
    p.set_defaults(func=cmd_upload)

    p = sub.add_parser("update", help="replace only the metagenomes of an existing release and tag it")
    p.add_argument("--repo", required=True)
    p.add_argument("--base-revision", required=True, help="release to build on, e.g. v2026.10")
    p.add_argument("--tag", required=True, help="new tag, e.g. v2026.12")
    p.add_argument("--metagenomes-dir", required=True, help="folder whose *.kmdb entries replace metagenomes/")
    p.add_argument("--metagenome-pattern", default="*.kmdb")
    p.add_argument("--metagenome-codec", choices=list(CODECS),
                   help="default: zstd, else pigz, else gzip; use none for already-gzipped files")
    p.add_argument("--list-pattern", help="only entries matching this go into metagenomes_to_scrub.txt "
                                          "on restore (others are still packed), e.g. '*.kmdb.fasta.gz'")
    p.add_argument("--staging", required=True, help="NEW, empty folder (everything in it is uploaded)")
    p.add_argument("--shard-gb", type=float, default=10)
    p.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--scan-workers", type=int, default=32)
    p.add_argument("--workers", type=int, default=8, help="upload workers")
    p.add_argument("--no-upload", action="store_true", help="pack + merge manifest only")
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=cmd_update)

    def add_restore_args(p):
        p.add_argument("--download-dir", required=True, help="where archives are / will be downloaded")
        p.add_argument("--dest", required=True, help="directory to restore into")
        p.add_argument("--rocksdb-dest", help="parent dir for the RocksDB (default: --dest)")
        p.add_argument("--rocksdb-name", help="override the RocksDB directory name on restore")
        p.add_argument("--jobs", type=int, default=4)
        p.add_argument("--skip-verify", action="store_true", help="skip sha256 of downloaded files")
        p.add_argument("--cleanup", action="store_true",
                       help="delete each archive right after it is verified and unpacked; with `pull` this "
                            "also downloads one archive at a time (low disk: ~unpacked size + jobs x shard)")
        p.add_argument("--force", action="store_true", help="overwrite existing RocksDB")
        p.add_argument("--no-genomes", action="store_true")
        p.add_argument("--no-metagenomes", action="store_true")
        p.add_argument("--no-rocksdb", action="store_true")

    p = sub.add_parser("pull", help="download from HF and restore")
    p.add_argument("--repo", required=True)
    p.add_argument("--revision", help="branch, tag or commit (default main)")
    p.add_argument("--workers", type=int, default=8)
    add_restore_args(p)
    p.set_defaults(func=cmd_pull)

    p = sub.add_parser("restore", help="restore from an already-downloaded folder")
    add_restore_args(p)
    p.set_defaults(func=cmd_restore)

    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()