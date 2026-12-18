"""Output files with a prefix, so that several commands can write into one folder (`--prefix`).

A command given ``--prefix drivers_`` writes its files as usual into a working folder inside ``--out`` and they are then
moved to ``--out`` under prefixed names. A name that already starts with the prefix keeps it; a name that starts with
the prefix's first word has that word replaced by the prefix (``drivers_x.tsv`` with ``drivers_by_study_`` becomes
``drivers_by_study_x.tsv``); any other name gets the prefix in front (``fig_units_x.png`` -> ``drivers_fig_units_x.png``).
Folders a command writes (the per-seed folder of `embed --seeds`) are renamed the same way; what is inside them is not.
"""
from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

EMBEDDING_NAME = "embedding.tsv"
EMBED_PREFIX = "embed_"          # the prefix other commands look for when a folder has no embedding.tsv


def prefixed_name(prefix: str, name: str) -> str:
    """The name of the file ``name`` under ``prefix`` (the rule of the module's text)."""
    if not prefix or name.startswith(prefix):
        return name
    first = prefix.split("_")[0] + "_"
    return prefix + (name[len(first):] if name.startswith(first) else name)


def check_prefix(prefix: str) -> str:
    if not prefix or "/" in prefix or "\\" in prefix or prefix.startswith("."):
        raise ValueError(f"--prefix {prefix!r}: a file-name prefix such as axis_ or drivers_")
    return prefix


def run_prefixed(out: str | Path, prefix: str, run) -> tuple:
    """Call ``run(working folder)`` and move what it wrote to ``out`` under prefixed names (files of the same names from
    an earlier run are replaced; a run that raises leaves ``out`` as it was). Returns (the value of ``run``, the names
    written)."""
    check_prefix(prefix)
    final = Path(out)
    final.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".writing_", dir=final))
    try:
        rc = run(work)
        names = []
        for p in sorted(work.iterdir()):          # also after a run that reports a failure: what it wrote says why
            dest = final / prefixed_name(prefix, p.name)
            if dest.is_dir() and not dest.is_symlink():
                shutil.rmtree(dest)
            elif dest.exists() or dest.is_symlink():
                dest.unlink()
            shutil.move(str(p), str(dest))
            names.append(dest.name)
        return rc, names
    finally:
        shutil.rmtree(work, ignore_errors=True)


def embed_output(path: str | Path) -> tuple:
    """Where the files of an `embed` or `extract` output are: (its embedding file, a function from a file or folder name of
    that output to its path). ``path`` is the folder (files as written, or with the prefix ``embed_``) or the embedding
    file itself, whose name may carry any prefix (``extract_GSE1_embedding.tsv``: the other files have the same one)."""
    p = Path(path)
    if p.is_dir():
        d = p
        pre = EMBED_PREFIX if not (d / EMBEDDING_NAME).exists() and (d / (EMBED_PREFIX + EMBEDDING_NAME)).exists() else ""
        emb = d / (pre + EMBEDDING_NAME)
    else:
        d, emb = p.parent, p
        pre = p.name[:-len(EMBEDDING_NAME)] if p.name.endswith(EMBEDDING_NAME) else ""
    return emb, (lambda name: d / (pre + name))
