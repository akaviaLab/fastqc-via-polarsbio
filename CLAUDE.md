# CLAUDE.md

## Project basics

- Package `fastqc_pb` (src layout); plan and status in `PLAN.md`.
- Environments differ between the user's computers, so check the current one
  (`ls -ld .venv`) instead of assuming. Always run tools as
  `.venv/bin/{python,pytest,ruff}`, which works on both:
  - WSL laptop: conda works. `.venv` is a symlink to the conda env
    `~/miniforge3/envs/fastqc-pb`, which also has FastQC 0.12.1, `java` and `javap`.
  - Linux computer: conda was failing. `.venv` is a plain virtualenv, without FastQC or Java.
  - `.vscode/settings.json` (`python-envs.*`: conda or venv) depends on the computer too, so
    don't commit local changes to it unless asked.
- Lint/format: `ruff check src tests && ruff format src tests` (line length 100).
- Type check: `.venv/bin/pyrefly check src tests` (config in `[tool.pyrefly]` in
  `pyproject.toml`; it also honours `# pyright: ignore` comments).
- Markdown lint: `markdownlint-cli2 "**/*.md"` (config `.markdownlint-cli2.yaml`, MD013 off;
  ignores `tests/data` and `.venv`). Installed with npm, in `/usr/local/bin` or `.venv/bin`
  depending on the computer.
- Pre-commit hook `.githooks/pre-commit` runs `ruff check --fix`, `ruff format` and
  `markdownlint-cli2 --fix` on staged files and re-stages them. It takes tools from
  `$FASTQC_PB_BIN`, else `.venv/bin`, and skips Markdown lint when `markdownlint-cli2` is
  missing. Enable per clone with `git config core.hooksPath .githooks`.
- Division of work: Claude writes tests and skeletons (signatures plus docstrings,
  bodies `raise NotImplementedError`); the user writes the implementations. Don't fill in
  `NotImplementedError` bodies unless asked.
- FastQC 0.12.1 is the reference. Verify behaviour against the real `fastqc` (toy inputs,
  or `javap -c` on its classes) rather than from memory. Look for them in
  `.venv/bin` first (put it on `PATH` so `fastqc` finds `java`); on a computer without them,
  say so rather than relying on memory alone.

## Code style

- Prefer early returns over chained or complicated one-line conditionals: one condition per
  `if`, each returning its result, with the default as the last `return`. Never nest
  `x if a else y if b else z`. If the value is needed in the middle of a function, move the
  choice into a small helper. A single short `x if a else y` is fine.

  ```python
  if value < error:
      return "fail"
  if value < warn:
      return "warn"
  return "pass"
  ```

## Docstring style: numpy

Every public function, method, property and dataclass gets a numpy-style docstring.
Docstrings in the skeleton are the spec, so they must be precise.

Structure, in this order (omit sections that don't apply):

```python
def base_groups(max_len: int, nogroup: bool = False) -> list[tuple[int, int]]:
    """Split positions ``1..max_len`` into FastQC's base groups.

    Optional details: the algorithm, FastQC quirks, examples.

    Parameters
    ----------
    max_len : int
        Longest read length.
    nogroup : bool, default False
        FastQC ``--nogroup``: never group.

    Returns
    -------
    groups : list of tuple of (int, int)
        The bins as 1-based inclusive ``(start, end)`` pairs.

    Raises
    ------
    ValueError
        When it is raised.
    """
```

Rules (ruff enforces pydocstyle with `convention = "numpy"`; `tests/` is exempt):

- **Summary line** is imperative (D401: "Return ...", "Compute ...", not "The ..." or a bare
  noun phrase), fits on one line and ends with a period (D400).

- **`Returns` always names the returned value** (`interval : int`, not just `int`), so it is
  clear *what* is returned (e.g. `linear_interval` returns `interval`, not `group_count`).
- **Types match the annotations exactly**, written the numpy way:
  - `X | Y` -> `X or Y`; three or more -> `X, Y or Z`
  - `list[X]` -> `list of X`; `tuple[a, b]` -> `tuple of (a, b)`; `dict[K, V]` -> `dict of {K: V}`
  - `Literal[...]` and its aliases (`Format`, `Status`) -> the value set, e.g. `{"pass", "warn", "fail"}`
  - `pl.DataFrame` / `pl.LazyFrame` -> `polars.DataFrame` / `polars.LazyFrame`
  - other aliases (e.g. `Limits`) keep their name
  - exception: when a function can only return part of a `Literal` alias, list only the
    values it can return (e.g. `detect_format` is annotated `-> Format` but documents
    `fmt : {"fastq", "bam"}`, since it never returns `"auto"`)
- **Defaults:** a `None` default -> `, optional` (drop `None` from the type); any other default ->
  `, default <value>` (e.g. `fmt : {"auto", "fastq", "bam"}, default "auto"`).
- **Dataclasses** use an `Attributes` section with the same type rules (no `__init__` docstring).
- **Properties** document only `Returns`.
- **QC module `compute(tables, cfg, limits)` functions** don't repeat their parameters; they are
  documented once in `src/fastqc_pb/modules/__init__.py`. Each `compute` documents
  `result : ModuleResult` (table rows, column dtypes) and how `status` is decided.
- Use double backticks for code (``` ``x`` ```) and `:func:` / `:class:` / `:data:` for cross-references.
- Docstrings that contain a backslash (e.g. showing `\t` / `\n`) must be raw docstrings
  (`r"""..."""`) with single backslashes (D301); don't escape them as `\\t` / `\\n`.
- When a signature changes, update its docstring types in the same edit.
