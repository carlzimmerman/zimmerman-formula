"""Install the pinned source inputs for a fresh spectrum replay, or check an existing tree."""
import argparse
import hashlib
from pathlib import Path
import tarfile
import tempfile

from run import SRC

SHA256 = "9696ae51ac759315cee62ba1fe223f2a6bc0c89eff8ee542c02fbb6597a37fff"
BUILD_INPUTS = {"Makefile", "main", "include", "tools", "source", "external"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="authors' classy-3.3.4.0.tar.gz from PyPI")
    parser.add_argument("--target", type=Path, default=SRC)
    args = parser.parse_args()
    if hashlib.sha256(args.archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Archive differs from the pinned PyPI release")
    with tarfile.open(args.archive) as archive:
        members = []
        for member in archive:
            parts = Path(member.name).parts
            if (member.isfile() and len(parts) >= 2 and parts[0] == "classy-3.3.4.0"
                    and parts[1] in BUILD_INPUTS and ".." not in parts):
                members.append((member, args.target.joinpath(*parts[1:])))
        assert len(members) == 114
        if args.target.exists():
            for member, path in members:
                if not path.is_file() or path.read_bytes() != archive.extractfile(member).read():
                    raise ValueError(f"Existing build input differs or is missing: {path}")
            print("Verified all 114 CLASS build inputs against the official source.")
            return
        args.target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.target.parent) as tmp:
            tree = Path(tmp)/"classy"
            for member, path in members:
                dest = tree/path.relative_to(args.target)
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(archive.extractfile(member).read())
            tree.rename(args.target)
        print(f"Restored 114 verified CLASS build inputs to {args.target}")


if __name__ == "__main__":
    main()
