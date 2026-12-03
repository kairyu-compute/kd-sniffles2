# Identity audit separates public LagottoSV branding from preserved Sniffles2 v2.8.1 wire compatibility

This audit inspects every source file, build manifest, native extension, test suite, and benchmark script across `optimized/`, `native/`, `tests/`, and `scripts/` before migrating the B7-final codebase into `LagottoSV 0.1.0rc1` inside the isolated worktree `lagottosv/` (branch `release/lagottosv-0.1.0rc1`). Every occurrence of upstream Sniffles2 identity is classified into one of five categories so public branding, Python namespaces, and binaries separate cleanly from Sniffles2 `v2.8.1` without breaking VCF or bidirectional `.snf` scientific compatibility.

## Five identity categories govern what changes and what stays immutable

| Category | Meaning | Migration action in `lagottosv/` (`0.1.0rc1`) |
| :--- | :--- | :--- |
| **Category 1: Public project identity** | Distribution name, CLI executable, help text, startup banner, repository/URLs, release docs | Migrate to `LagottoSV` / `lagottosv` / `0.1.0rc1` with explicit Sniffles2 `v2.8.1` provenance |
| **Category 2: Internal implementation identity** | Python package imports, native extension package, logger names, exception/entrypoint names | Migrate `sniffles.*` -> `lagottosv.*` and `sniffles_native.*` -> `lagottosv._native.*` so coexistence with `sniffles==2.8.1` touches zero shared files |
| **Category 3: Scientific compatibility metadata** | VCF headers/record IDs, SNF format version, SNF `build` check (`< '2.5.3'`), SNF pickle class paths | **Preserve strictly** so `B0`, `B7`, and `B8` (`LagottoSV`) produce `100%` exact VCFs and interoperate in all `3x3` SNF combine directions |
| **Category 4: Historical provenance** | Upstream copyright headers, frozen `upstream/` and `optimized/` B7 trees, archived B7 docs, patches, RSI ledger | **Preserve untouched** (`upstream/` and `optimized/main` remain frozen; B7 docs archived in `results/validation/b7_frozen_docs/`) |
| **Category 5: External dependency or attribution** | `pysam`, `htslib`, `libdeflate`, `numpy`, `edlib`, `pyspoa`, `psutil`, `cython`, upstream Sniffles2 citations | Document accurately in `THIRD_PARTY_NOTICES.md`, `AUTHORS.md`, `CITATION.cff`, and `PROVENANCE.md` |

## Complete 13-surface audit maps every file and symbol across the workspace

### 1. Distribution package names and build manifests

- `optimized/setup.cfg:2-11,29` (`name = sniffles`, `version = 2.8.1`, upstream author emails/URLs, `scripts = src/sniffles/sniffles`) and `optimized/setup.py:4-10`: **Category 1**. Replaced in `lagottosv/` by unified PEP 621 `pyproject.toml` + `setup.py` building distribution `lagottosv` version `0.1.0rc1` (single self-contained wheel and sdist including `lagottosv._native`, with `LAGOTTOSV_PURE_PYTHON=1` and `LAGOTTOSV_DISABLE_NEON=1` toggles).
- `native/setup.py:54-99` (`name="sniffles-native"`, `packages=["sniffles_native"]`): **Category 1 & 2**. Folded into `lagottosv/setup.py` as `lagottosv._native.*` extensions inside the single `lagottosv` distribution. `native/` itself stays frozen (**Category 4**).
- `optimized/.gitignore:2` (`src/sniffles.egg-info`): **Category 2**. Updated in `lagottosv/.gitignore` to ignore `src/lagottosv.egg-info`, `build/`, `dist/`, and generated Cython `.c` files.

### 2. Python import namespaces

- All 19 modules in `optimized/src/sniffles/` (`cluster.py`, `config.py`, `consensus.py`, `coverage_engine.py`, `genotyping.py`, `leadprov.py`, `local_asm.py`, `parallel.py`, `postprocessing.py`, `region.py`, `result.py`, `snf.py`, `snfp.py`, `sv.py`, `util.py`, `vcf.py`, `utils/resmon.py`, `utils/term_colors.py`, `__init__.py`) and `optimized/src/sniffles/sniffles` import from `sniffles.*`: **Category 2**.
- Action: Move `src/sniffles/` -> `src/lagottosv/` and rewrite every internal import to `lagottosv.*`. Keep zero files under `sniffles/` or `sniffles_native/` in `site-packages` so `lagottosv` and upstream `sniffles==2.8.1` install side by side cleanly in one virtual environment.

### 3. CLI entry points and script invocation

- `optimized/setup.cfg:29` installs `src/sniffles/sniffles` via legacy `scripts` (which copies the script into `bin/sniffles`): **Category 1 & 2**.
- Action: Convert `src/sniffles/sniffles` to `src/lagottosv/cli.py` exposing `main(argv=None)`, add `src/lagottosv/__main__.py` supporting `python -m lagottosv`, and declare `[project.scripts] lagottosv = "lagottosv.cli:main"` in `lagottosv/pyproject.toml`. Do not install a `sniffles` executable.

### 4. Native extension module names and backend selection

- `optimized/src/sniffles/leadprov.py:30-37` and `consensus.py:17-20` import `sniffles_native`: **Category 2**.
- `native/sniffles_native/{__init__.py, _prefilter.pyx, _lead_extract.pyx, _consensus.pyx, _neon_kernels.h}`: **Category 2** (`sniffles_native._prefilter` -> `lagottosv._native._prefilter`, etc.; internal codename `Truffle Engine`).
- Action: Add `LAGOTTOSV_FORCE_PYTHON=1` runtime bypass before importing `lagottosv._native`, add fail-closed import-time `dladdr` single-HTSlib image verification and struct ABI contract verification in `lagottosv/_native/__init__.py` (see [ABI_CONTRACT.md](ABI_CONTRACT.md)), expose `backend_info()`, and integrate all 4 safety hardening fixes from the native safety and reproducibility audit.

### 5. Version and provenance constants

- `optimized/src/sniffles/config.py:30-32` defines `VERSION = "Sniffles2"`, `BUILD = "2.8.1"`, `SNF_VERSION = "S2_rc4"`: **Category 3** (used directly in VCF `##source=`, `##genotypeSource=`, and SNF `header['config']['build']` compatibility checks).
- Action: Add authoritative `src/lagottosv/_version.py` carrying `PROJECT_NAME = "LagottoSV"`, `RELEASE_VERSION = "0.1.0rc1"`, `UPSTREAM_NAME = "Sniffles2"`, `UPSTREAM_VERSION = "2.8.1"`, `UPSTREAM_COMMIT = "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"`, `B7_REFERENCE_COMMIT = "a501f259d37d1b1e79ba65fc6e015c80a52d746a"`, `SNF_FORMAT_VERSION = "S2_rc4"`, `VCF_ID_PREFIX = "Sniffles2."`, `NATIVE_CODENAME = "Truffle Engine"`, and dynamic `detect_native_backend()`. Keep `config.py`'s `VERSION`, `BUILD`, and `SNF_VERSION` bound to `_version.UPSTREAM_NAME`, `_version.UPSTREAM_VERSION`, and `_version.SNF_FORMAT_VERSION`.

### 6. CLI program names, help, startup banner, errors, and loggers

- `config.py:145-168, 215-217, 394, 494`: CLI usage, examples, `--help`, `--expert-help`, and `--version` display `Sniffles2` / `sniffles` (**Category 1**). Action: Update usage/examples/help to `lagottosv`, update `--version` to call `_version.format_version_string()`, and note Sniffles2 `v2.8.1` lineage cleanly.
- `cli.py:151`, `util.py:139`, `cli.py:828, 843`, and logger names across `cli.py`, `parallel.py`, `postprocessing.py`, `local_asm.py`, `sv.py`, `utils/resmon.py`, `_lead_extract.pyx`: **Category 1 & 2**. Action: Update startup log line to identify `LagottoSV 0.1.0rc1 (derived from Sniffles2 v2.8.1)` + active backend, error prefix to `LagottoSV Error: `, and logger namespace from `sniffles.*` to `lagottosv.*`.

### 7. VCF metadata headers

- `vcf.py:123`: `##source=Sniffles2_2.8.1` (`f"source={self.config.version}_{self.config.build}"`): **Category 3**.
- `vcf.py:457`: `##genotypeSource=Sniffles2_2.8.1`: **Category 3**.
- `vcf.py:169`: `##FILTER=<ID=GT_FAILED,Description="Sniffles was unable to genotype this call.">`: **Category 3** (exact header line checked by `scripts/compare_vcf.py` without ignoring `FILTER` lines!).
- Action: Keep `vcf.py:123`, `vcf.py:169`, and `vcf.py:457` strictly identical to upstream `v2.8.1` so `scripts/compare_vcf.py` passes with default strict header checking (`--ignore-version-header` not even needed!).

### 8. VCF record ID prefixes

- `config.py:631`: `self.id_prefix = "Sniffles2."` (`vcf.py:350`: `self.config.id_prefix + call.id`, emitting `Sniffles2.DEL.1S0`): **Category 3**.
- Action: Preserve `self.id_prefix = _version.VCF_ID_PREFIX` (`"Sniffles2."`) identically so every VCF `ID` column matches upstream `v2.8.1` and `B7-final` byte-for-byte.

### 9. SNF header metadata and `reqc` version check

- `snf.py:69-82`: `SNFileBase.reqc` partitions `self.header['config']['build']` on `'-'` and compares `build < '2.5.3'` lexicographically! If `config.build` were changed to `"0.1.0rc1"`, upstream `v2.8.1` would evaluate `'0.1.0rc1' < '2.5.3' == True` and trigger **false `reqc = True` re-QC**, corrupting cross-version `combine` results (**Category 3**).
- `snf.py:189-195`: `_create_header` serializes `{"config": cfg_dict, "index": main_index, "snf_candidate_count": snf_candidate_count}` with `memory_budget` stripped.
- Action: Keep `config.version = "Sniffles2"`, `config.build = "2.8.1"`, and `config.snf_format_version = "S2_rc4"` inside `header["config"]`, strip LagottoSV-only runtime attributes (such as `memory_budget`), and attach non-intrusive top-level `"producer"` JSON metadata (`{"name": "LagottoSV", "version": "0.1.0rc1", "derived_from": "Sniffles2 v2.8.1", "upstream_commit": "684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3"}`), which both upstream `v2.8.1` and `scripts/compare_snf.py` tolerate transparently.

### 10. Serialization and deserialization paths

- `snf.py:102-106` (`serialize_block` / `unserialize_block`) uses `pickle.dumps` / `pickle.loads` inside gzipped `100 kb` blocks: **Category 3** (critical cross-version wire boundary).
- `leadprov.py:849` (`--dev-cache` optional developer cache `.pickle`): **Category 2** (internal developer scratch cache only, not a public interchange format).

### 11. Pickle module and class identities (closed 7-class SNF wire contract)

When `SVCall` lives in `lagottosv.sv`, raw `pickle.dumps(..., protocol=4)` emits `STACK_GLOBAL` referencing `("lagottosv.sv", "SVCall")`, which raises `ModuleNotFoundError: No module named 'lagottosv'` inside upstream Sniffles2 `v2.8.1` (`B0`) or `B7-final`. Conversely, upstream `.snf` files emit `("sniffles.sv", "SVCall")`, which raises `ModuleNotFoundError: No module named 'sniffles'` inside a standalone `LagottoSV` environment (**Category 3**).

The closed 7-class SNF wire contract covers every custom class serialized in Sniffles2 `.snf` and population `.snf` blocks:

| LagottoSV runtime class | Canonical SNF wire class (upstream `v2.8.1`) |
| :--- | :--- |
| `lagottosv.sv.SVCall` | `sniffles.sv.SVCall` |
| `lagottosv.sv.SVCallBNDInfo` | `sniffles.sv.SVCallBNDInfo` |
| `lagottosv.sv.ForwardDifferenceWelford` | `sniffles.sv.ForwardDifferenceWelford` |
| `lagottosv.sv.SVCallPostprocessingInfo` | `sniffles.sv.SVCallPostprocessingInfo` |
| `lagottosv.snfp.PopulationVariant` | `sniffles.snfp.PopulationVariant` |
| `lagottosv.snfp.PopulationInfo` | `sniffles.snfp.PopulationInfo` |
| `lagottosv.region.Region` | `sniffles.region.Region` |

- **On write (`serialize_block`):** Serialize with C `pickle.dumps(..., protocol=4)` and apply a frame-aware `pickletools.genops` canonicalizer guarded by `if b"lagottosv." in data:`. Replace ONLY `STACK_GLOBAL` opcodes resolving one of the 7 closed classes with `POP; POP; SHORT_BINUNICODE <canon_mod>; SHORT_BINUNICODE <canon_name>; STACK_GLOBAL` without emitting any new `MEMOIZE` opcodes and without modifying any string literal in the stream (so memo indices stay invariant and adversarial read names like `"lagottosv.sv"` are never corrupted), then update every 8-byte little-endian `FRAME` length header to match exact byte offsets.
- **On read (`unserialize_block`):** Use `_SNFCompatUnpickler(pickle.Unpickler)` overriding `find_class(module, name)` ONLY for the closed 7-class `sniffles.* -> lagottosv.*` map and safe built-in/numpy/lagottosv types (rejecting arbitrary dynamic or disallowed classes with `pickle.UnpicklingError`).

### 12. Multiprocessing worker imports and Darwin `fork()` lifecycle

- `cli.py:91-92` sets `multiprocessing.set_start_method("fork")` on `darwin` (preserving `force=False` / checking `get_start_method(allow_none=True)` so repeated programmatic calls to `main()` never crash with `RuntimeError: context has already been set`).
- Workers inherit `lagottosv.*` via `fork()` and pass pickled `Task` / `Result` objects solely inside the same `lagottosv` process tree (**Category 2**).
- Hardening fix #2 (`b8_native_safety_and_repro_audit.md`): defer `vcf_out.open_reference()` until after initial worker `fork()` (building `.fai` pre-fork if absent, closing `vcf_in_handle` before `fork()` in `genotype_vcf`), and poll `ResourceMonitor` synchronously on `MainThread` inside the event-driven dispatch loop (plus `pause_for_fork()`/`resume_after_fork()` safety) so `SnifflesWorker.maybe_recycle()` NEVER calls `os.fork()` with 2 active OS threads on macOS.

### 13. Test fixtures, benchmark scripts, and comparators

- `tests/unit/`, `tests/integration/`, `tests/differential/run_diff_suite.py`, `tests/sanitizers/`, `scripts/compare_vcf.py`, `scripts/compare_snf.py`, `scripts/run_benchmark.py`: **Category 4** (frozen workspace harness targeting `.venv-upstream` and `.venv-opt`; must NOT be modified).
- `lagottosv/src/tests/`: internal upstream unit tests inside the `lagottosv` worktree (**Category 2**) updated to import from `lagottosv.*`.
- New automated migration suite `tests/migration/test_lagottosv_identity_and_compat.py` (and mirrored in `lagottosv/tests/migration/`): validates `_version.py`, `lagottosv --version`/`--help`, `LAGOTTOSV_FORCE_PYTHON=1`, `dladdr` ABI guard, SNF protocol-4 `STACK_GLOBAL` canonicalizer with adversarial `"lagottosv.sv"` read names and multi-frame (`> 150 KiB`) blocks, `reqc == False`, and VCF header/ID preservation.
