#!/usr/bin/env python3
"""Score a fixed species tree with ASTRAL-III and write localPP-annotated Newick."""

import argparse
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import BadZipFile, ZipFile

ASTRAL_ARCHIVE = Path(__file__).resolve().parents[1] / "ASTRAL" / "Astral.5.7.8.zip"
ASTRAL_JAR = "Astral/astral.5.7.8.jar"
ASTRAL_LIBRARIES = ("main.jar", "JSAP-2.1.jar", "colt.jar")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species_tree", type=Path, help="TREE-QMC species tree in Newick format")
    parser.add_argument("gene_trees", type=Path, help="Input gene trees in Newick format")
    parser.add_argument("output", type=Path, help="LocalPP-annotated output tree")
    args = parser.parse_args()

    for path in (args.species_tree, args.gene_trees):
        if not path.is_file():
            parser.error(f"Input file does not exist: {path}")
        if args.output.resolve() == path.resolve():
            parser.error("Output must be a different file from the inputs")

    java = shutil.which("java")
    if java is None:
        parser.error("Java was not found on PATH")

    try:
        with TemporaryDirectory(prefix="astral-") as runtime:
            with ZipFile(ASTRAL_ARCHIVE) as archive:
                archive.extract(ASTRAL_JAR, runtime)
                for library in ASTRAL_LIBRARIES:
                    archive.extract(f"Astral/lib/{library}", runtime)

            # Publish the output only after ASTRAL has scored the tree successfully.
            with TemporaryDirectory(prefix=".astral-", dir=args.output.parent) as staging:
                scored_tree = Path(staging) / "scored.tre"
                # In ASTRAL -t 3, NewickWriter writes the localPP node data
                # before the parent distance, as in )0.95:0.12.
                subprocess.run(
                    [
                        java, "-jar", str(Path(runtime) / ASTRAL_JAR),
                        "-i", str(args.gene_trees), "-q", str(args.species_tree),
                        "-t", "3", "-o", str(scored_tree),
                    ],
                    check=True,
                )
                if not scored_tree.is_file() or scored_tree.stat().st_size == 0:
                    raise ValueError("ASTRAL produced no scored tree")
                scored_tree.replace(args.output)
    except subprocess.CalledProcessError as error:
        parser.exit(1, f"{parser.prog}: ASTRAL exited with status {error.returncode}\n")
    except (OSError, BadZipFile, KeyError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
