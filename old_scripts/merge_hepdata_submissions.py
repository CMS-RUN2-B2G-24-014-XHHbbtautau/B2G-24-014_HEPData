#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import re
import shutil
import tarfile
from pathlib import Path


def find_table_yamls(root: Path):
    """Find all *.yaml except submission.yaml under root."""
    return sorted([p for p in root.rglob("*.yaml") if p.name.lower() != "submission.yaml"])


def guess_table_name_from_yaml(table_yaml: Path) -> str:
    """Extract 'name:' from a table yaml; fallback to filename stem."""
    try:
        lines = table_yaml.read_text(encoding="utf-8", errors="ignore").splitlines()
    except Exception:
        return table_yaml.stem

    for ln in lines[:250]:
        m = re.match(r'^\s*name\s*:\s*(.+?)\s*$', ln)
        if m:
            val = m.group(1).strip()
            if (val.startswith('"') and val.endswith('"')) or (val.startswith("'") and val.endswith("'")):
                val = val[1:-1]
            return val
    return table_yaml.stem


def pick_template_submission_yaml(copied_roots):
    """
    Pick the best template submission.yaml from copied roots.
    Preference: a file that contains any top-level block that has 'data_file:' inside it.
    Fallback: first submission.yaml found.
    """
    first = None
    for r in copied_roots:
        cand = r / "submission.yaml"
        if not cand.exists():
            continue
        if first is None:
            first = cand

        txt = cand.read_text(encoding="utf-8", errors="ignore")
        if detect_table_block_key(txt) is not None:
            return cand

    return first


def indent_of(line: str) -> str:
    return re.match(r"^(\s*)", line).group(1)


def detect_table_block_key(template_text: str):
    """
    Detect which top-level key holds the table list by finding a block
    that contains 'data_file:' entries.
    Returns dict with:
      key, start_idx, end_idx, base_indent, item_indent
    or None if not found.
    """
    lines = template_text.splitlines()

    # Candidate "key:" lines
    for i, ln in enumerate(lines):
        mkey = re.match(r"^(\s*)([A-Za-z_][A-Za-z0-9_]*)\s*:\s*$", ln)
        if not mkey:
            continue

        base_indent = mkey.group(1)
        key = mkey.group(2)

        # Scan forward until next sibling key (indent <= base_indent)
        j = i + 1
        saw_data_file = False
        first_item_indent = None

        while j < len(lines):
            cur = lines[j]
            if not cur.strip():
                j += 1
                continue

            # sibling/top-level key starts -> stop block
            mk2 = re.match(r"^(\s*)([A-Za-z_][A-Za-z0-9_]*)\s*:\s*$", cur)
            if mk2 and len(mk2.group(1)) <= len(base_indent):
                break

            # detect list item indent
            mi = re.match(r"^(\s*)-\s+", cur)
            if mi and first_item_indent is None:
                first_item_indent = mi.group(1)

            if re.search(r"^\s*data_file\s*:\s*", cur):
                saw_data_file = True

            j += 1

        if saw_data_file:
            # Determine item indent (if missing, default base+2)
            item_indent = first_item_indent if first_item_indent is not None else (base_indent + "  ")
            return {
                "key": key,
                "start_idx": i,
                "end_idx": j,  # exclusive
                "base_indent": base_indent,
                "item_indent": item_indent,
            }

    return None


def replace_table_block(template_text: str, new_entries):
    """
    Replace the detected table list block (the one containing data_file:)
    with new table entries. Keeps all other fields unchanged.

    new_entries: list of (name, data_file_relpath)
    """
    info = detect_table_block_key(template_text)
    if info is None:
        raise RuntimeError(
            "Could not detect a table-list block containing 'data_file:' in template submission.yaml. "
            "Pass --template pointing to a submission.yaml that passes `hepdata-validate -f`."
        )

    lines = template_text.splitlines()
    base_indent = info["base_indent"]
    item_indent = info["item_indent"]
    key = info["key"]
    start = info["start_idx"]
    end = info["end_idx"]

    out = []
    out.append(f"{base_indent}{key}:")
    for name, path in new_entries:
        out.append(f'{item_indent}- name: "{name}"')
        out.append(f'{item_indent}  data_file: "{path}"')

    new_lines = lines[:start] + out + lines[end:]
    return "\n".join(new_lines) + "\n", key


def make_tarball(outdir: Path, labels, tarname="submission.tar.gz"):
    tarpath = outdir / tarname
    if tarpath.exists():
        tarpath.unlink()

    with tarfile.open(tarpath, "w:gz") as tar:
        tar.add(outdir / "submission.yaml", arcname="submission.yaml")
        for lab in labels:
            labdir = outdir / lab
            if not labdir.exists():
                continue
            for p in sorted(labdir.rglob("*")):
                if p.is_dir():
                    continue
                tar.add(p, arcname=str(p.relative_to(outdir)).replace("\\", "/"))

    return tarpath


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True, help="Combined output directory")
    ap.add_argument("--input", action="append", required=True,
                    help="Repeatable: LABEL=PATH_TO_HEPDATA_OUTPUT_DIR")
    ap.add_argument("--clean_outdir", action="store_true",
                    help="Delete --outdir first to avoid stale leftovers")
    ap.add_argument("--template", default="",
                    help="Optional: explicit path to a schema-valid submission.yaml template (recommended)")
    ap.add_argument("--drop_nested_submission_yaml", action="store_true",
                    help="Remove label/submission.yaml after copying (optional)")
    args = ap.parse_args()

    outdir = Path(args.outdir).resolve()
    if args.clean_outdir and outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    labels = []
    copied_roots = []

    # Copy each input dir into outdir/<label>/
    for spec in args.input:
        if "=" not in spec:
            raise RuntimeError("Bad --input. Expected LABEL=PATH")
        label, inpath = spec.split("=", 1)
        label = label.strip()
        src = Path(inpath.strip()).resolve()
        if not src.exists():
            raise RuntimeError(f"Input path not found: {src}")

        dest = outdir / label
        if dest.exists():
            shutil.rmtree(dest)
        shutil.copytree(src, dest)

        labels.append(label)
        copied_roots.append(dest)

        if args.drop_nested_submission_yaml:
            nested = dest / "submission.yaml"
            if nested.exists():
                nested.unlink()

    # Choose template
    if args.template:
        template_path = Path(args.template).resolve()
        if not template_path.exists():
            raise RuntimeError(f"--template not found: {template_path}")
    else:
        template_path = pick_template_submission_yaml(copied_roots)

    if template_path is None or not template_path.exists():
        raise RuntimeError("No submission.yaml found in inputs (or template not provided).")

    template_text = template_path.read_text(encoding="utf-8", errors="ignore")

    # Collect all table yamls (excluding submission.yaml)
    table_yamls = []
    for lab in labels:
        table_yamls.extend(find_table_yamls(outdir / lab))

    if not table_yamls:
        raise RuntimeError(f"No table YAMLs found under {outdir}/<label>/ .")

    # Build combined entries
    entries = []
    for y in sorted(table_yamls):
        name = guess_table_name_from_yaml(y)
        rel = str(y.relative_to(outdir)).replace("\\", "/")
        entries.append((name, rel))

    combined_text, key_used = replace_table_block(template_text, entries)
    (outdir / "submission.yaml").write_text(combined_text, encoding="utf-8")

    tarpath = make_tarball(outdir, labels)

    print(f"[OK] Template used: {template_path}")
    print(f"[OK] Replaced table block key: {key_used}")
    print(f"[OK] Wrote: {outdir / 'submission.yaml'}  ({len(entries)} tables)")
    print(f"[OK] Wrote: {tarpath}")
    print("\nValidate with:")
    print(f"  cd {outdir}")
    print("  hepdata-validate -f submission.yaml")
    print("  hepdata-validate -a submission.tar.gz")


if __name__ == "__main__":
    main()
