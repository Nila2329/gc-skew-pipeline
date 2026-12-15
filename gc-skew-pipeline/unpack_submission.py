#!/usr/bin/env python3
"""
unpack_submission.py - recreate the project's files from the single
concatenated code file written by make_submission.sh.

Usage: unpack_submission.py submission_code.txt -o OUTPUT_DIR

Exit codes: 0 success, 2 bad arguments, 3 input missing or contains no
file headers, 4 a header names an unsafe path (absolute or containing '..').
"""

import argparse
import re
import sys
from pathlib import Path, PurePosixPath

# Matches a header line: '----- 8< --- <filename> --------'
HEADER = re.compile(r"^-{5} 8< -{3} (?P<name>\S+) -{8}$")


def split_code_file(text: str) -> dict[str, str]:
    """Return {filename: content} for every file in the code file."""
    files: dict[str, list[str]] = {}
    current = None
    for line in text.splitlines(keepends=True):
        m = HEADER.match(line.rstrip("\n"))
        if m:
            current = m.group("name")
            files[current] = []
        elif current is not None:
            files[current].append(line)
    # make_submission.sh adds one blank separator line after each file
    return {name: "".join(lines)[:-1] if "".join(lines).endswith("\n\n") else "".join(lines)
            for name, lines in files.items()}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="Unpack a concatenated code file.")
    p.add_argument("codefile", type=Path)
    p.add_argument("-o", "--outdir", type=Path, required=True)
    a = p.parse_args(argv)

    if not a.codefile.is_file():
        print(f"error: {a.codefile} not found", file=sys.stderr)
        return 3
    files = split_code_file(a.codefile.read_text())
    if not files:
        print("error: no file headers found", file=sys.stderr)
        return 3
    for name, content in files.items():
        rel = PurePosixPath(name)
        if rel.is_absolute() or ".." in rel.parts:
            print(f"error: unsafe file name in header: {name}", file=sys.stderr)
            return 4
        dest = a.outdir / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(content)
        if content.startswith("#!"):
            dest.chmod(0o755)
    print(f"unpacked {len(files)} files into {a.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
