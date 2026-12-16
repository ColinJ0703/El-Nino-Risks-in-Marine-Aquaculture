"""Verify the deposited files and prepare a fresh working copy of the analysis."""
import argparse
from base64 import b64decode
from contextlib import ExitStack, contextmanager
from gzip import compress as gzip_compress
from hashlib import file_digest, sha256
import json
from lzma import decompress as xz_decompress
from pathlib import Path, PurePosixPath
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo

SHARED = Path(__file__).resolve().parent
ROOT = SHARED.parents[1]

MODEL_TABLES = (
    "Part4/Source_Data/csv/Figure4/source_data/09_cumulative_network_edges.csv",
    "Reproduction/workflow/longterm/inputs/longterm_joint/frozen_future_core.csv.gz",
    "Reproduction/workflow/longterm/inputs/uncertainty_diagnostic/static_fit_draws.csv",
    "Reproduction/workflow/longterm/inputs/uncertainty_diagnostic/loading_draws.csv.gz",
    "QA/Alternative_Supply_Weights.csv",
)


def relative(name):
    path = PurePosixPath(name)
    if not path.parts or path.is_absolute() or ".." in path.parts or ":" in name or "\\" in name:
        raise ValueError(f"Invalid relative path: {name}")
    return Path(*path.parts)


def read_index(name):
    return json.loads((SHARED / name).read_text(encoding="utf-8"))


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def normalized_text(data):
    return data.replace(b"\r\n", b"\n")


def canonical_text(data, entry):
    normalized = normalized_text(data)
    if sha256(normalized).hexdigest() != entry["lf_sha256"]:
        raise ValueError("Text differs from the deposited file")
    if entry["newline"] == "crlf":
        return normalized.replace(b"\n", b"\r\n")
    return normalized


def verify(root, files):
    for name, entry in files.items():
        path = root / relative(name)
        actual = digest(path)
        if isinstance(entry, dict):
            if actual == entry["sha256"]:
                continue
            if sha256(canonical_text(path.read_bytes(), entry)).hexdigest() == entry["sha256"]:
                continue
        elif actual == entry:
            continue
        raise ValueError(f"SHA-256 mismatch: {name}")
    print(f"PASS: {len(files)} files match SHA-256.")


def restore_csv_archive(source, target, record):
    """Restore the original member names for the analysis from compact table data."""
    with ZipFile(source) as deposited, ZipFile(target, "w", ZIP_DEFLATED) as restored:
        for member in record["members"]:
            relative(member)
            if member in record["xz_csv"]:
                packed_name = member.removesuffix(".gz") + ".xz"
                data = xz_decompress(deposited.read(packed_name))
                if sha256(data).hexdigest() != record["xz_csv"][member]:
                    raise ValueError(f"CSV checksum mismatch: {member}")
                payload = gzip_compress(data, compresslevel=6, mtime=0)
            elif member in record["literal_members"]:
                payload = b64decode(record["literal_members"][member], validate=True)
            else:
                payload = deposited.read(member)
            compression = ZIP_STORED if member.endswith(".gz") else ZIP_DEFLATED
            restored.writestr(ZipInfo(member), payload, compress_type=compression)


@contextmanager
def source_resolver(root, parts):
    with TemporaryDirectory(prefix="aquaculture-upload-") as scratch:
        cache = Path(scratch)

        def locate(name):
            if name not in parts:
                return root / relative(name)
            target = cache / relative(name)
            if not target.is_file():
                record = parts[name]
                target.parent.mkdir(parents=True, exist_ok=True)
                if "zip" in record:
                    restore_csv_archive(locate(record["zip"]), target, record)
                else:
                    with target.open("wb") as output:
                        for archive, member in record["parts"]:
                            relative(member)
                            with ZipFile(root / relative(archive)) as chunk, chunk.open(member) as data:
                                shutil.copyfileobj(data, output)
                    if digest(target) != record["sha256"]:
                        raise ValueError(f"Cannot restore the deposited file: {name}")
            return target

        yield locate


def copy_inputs(locate, layout, workdir, checks=None):
    with ExitStack() as stack:
        archives = {}
        for source, targets in layout.items():
            container, packed, member = source.partition("!")
            location = locate(container)
            if packed:
                relative(member)
                if location not in archives:
                    archives[location] = stack.enter_context(ZipFile(location))
            for target in targets:
                destination = workdir / relative(target)
                destination.parent.mkdir(parents=True, exist_ok=True)
                if packed:
                    with archives[location].open(member) as item, destination.open("wb") as output:
                        shutil.copyfileobj(item, output)
                else:
                    entry = (checks or {}).get(container)
                    if isinstance(entry, dict):
                        destination.write_bytes(canonical_text(location.read_bytes(), entry))
                    else:
                        shutil.copyfile(location, destination)


def restore_paired_outcomes(tables, target):
    """Combine the two Supplementary Data 4 files without changing the NumPy arrays."""
    # NPZ stores one NPY member per array. Both files carry the same row indices.
    with ZipFile(tables / "paired_outcomes_production.npz") as production, \
            ZipFile(tables / "paired_outcomes_sourcing.npz") as sourcing:
        common = {"model.npy", "draw.npy"}
        if set(production.namelist()) & set(sourcing.namelist()) != common:
            raise ValueError("Unexpected shared arrays in Supplementary Data 4")
        for key in common:
            if production.read(key) != sourcing.read(key):
                raise ValueError(f"Unmatched model or refit index: {key}")
        with ZipFile(target, "w", compression=ZIP_DEFLATED) as output:
            for part in (production, sourcing):
                for name in part.namelist():
                    if part is sourcing and name in common:
                        continue
                    with output.open(name, "w", force_zip64=True) as member:
                        member.write(part.read(name))


def prepare(workdir, layout, local_inputs):
    if workdir.exists() and (not workdir.is_dir() or any(workdir.iterdir())):
        raise ValueError(f"Choose a fresh empty work directory: {workdir}")
    upstream = read_index("upstream_layout.json") if local_inputs else {}
    if local_inputs:
        verify(local_inputs, {name: row["sha256"] for name, row in upstream.items()})
    workdir.mkdir(parents=True, exist_ok=True)
    with source_resolver(ROOT, read_index("upload_parts.json")) as locate:
        copy_inputs(locate, layout, workdir, read_index("file_checksums.json"))
    if local_inputs:
        copy_inputs(lambda name: local_inputs / relative(name),
                    {name: row["paths"] for name, row in upstream.items()}, workdir)
    reference = workdir / "reference"
    restore_paired_outcomes(ROOT / "SI" / "Tables", reference / "paired_outcomes.npz")
    with ZipFile(reference / "Model_Input_Tables.zip", "w", compression=ZIP_DEFLATED) as archive:
        for name in MODEL_TABLES:
            archive.write(workdir / "original" / relative(name), name)
    # Several secondary scripts read deposited intermediate results from the
    # original addendum tree. They can be run without downloading upstream data.
    for asset, target in (
        ("Supplementary_Data_2_full_csv_updated.zip",
         workdir / "addendum" / "Supplementary_Analyses_20261127"),
        ("Supplementary_Data_3_full_csv.zip", reference / "Supplementary_Data_3"),
    ):
        with ZipFile(reference / asset) as archive:
            for name in archive.namelist():
                relative(name)
            archive.extractall(target)
    print(f"Prepared analysis, reference data and figure inputs under {workdir}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, default=SHARED / "fresh_runs")
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--local-inputs", type=Path, help="add the optional local upstream backup")
    args = parser.parse_args()
    verify(ROOT, read_index("file_checksums.json"))
    if not args.verify_only:
        prepare(args.workdir.resolve(), read_index("workspace_layout.json"), args.local_inputs)


if __name__ == "__main__":
    main()
