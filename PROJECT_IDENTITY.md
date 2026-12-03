# LagottoSV defines an independent identity for the Apple Silicon structural variant caller

LagottoSV replaces the upstream `sniffles` project branding with a cleared, standalone identity so users and packagers can distinguish this macOS Apple Silicon (`arm64`) derivative from upstream Sniffles2 without confusion or namespace collision.

## Name, etymology, and identifiers

- **Project name**: `LagottoSV` (informal short name: `Lagotto`)
- **Etymology**: Named after the *Lagotto Romagnolo*, an Italian scent hound bred to locate truffles underground with high precision, paired with `SV` for structural variant.
- **Tagline**: `Sniff out variation. Carry less.`
- **Distribution and Python package name**: `lagottosv`
- **CLI executable**: `lagottosv` (`python -m lagottosv` also runs the CLI; no `sniffles` console script or `sniffles` Python module is installed)
- **Native acceleration engine**: `lagottosv._rust_core` via `lagottosv._native` (internal engineering codename: `Truffle Engine`)
- **Release candidate version**: `0.2.0rc1`

Live API name-clearance checks confirmed zero collisions for `lagottosv` across GitHub, PyPI, Bioconda, conda-forge, `bio.tools`, PubMed, Europe PMC, bioRxiv/medRxiv, and Zenodo; see [NAMING_CLEARANCE.md](NAMING_CLEARANCE.md). Because `truffle` collides on PyPI (`truffle 0.1.dev0`) and PubMed (`PMID 31178127`, TRUFFLE IBD software), `Truffle Engine` is used strictly as an internal codename and never as a public package name.

## Authoritative version and provenance output

Running `lagottosv --version` prints the release version, exact upstream Sniffles2 version and commit hash, and active Rust or pure-Python runtime backend (without exposing local build-host paths):

```text
LagottoSV 0.2.0rc1
Derived from Sniffles2 v2.8.1
Upstream commit: 684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3
Native backend: Truffle Engine (Rust cp311-abi3, arm64 NEON, cpu=apple-m1)
```

Setting `LAGOTTOSV_FORCE_PYTHON=1` switches the backend line to `pure-Python fallback (forced via LAGOTTOSV_FORCE_PYTHON=1)` and bypasses `lagottosv._rust_core` completely.

## Deliberate wire-compatibility invariants

To keep LagottoSV drop-in compatible with Sniffles2 `v2.8.1` bioinformatics pipelines, the following wire-format identifiers remain unchanged (see [MIGRATION_AUDIT.md](MIGRATION_AUDIT.md)):

- VCF header line `##source=Sniffles2_2.8.1` and VCF record ID prefix `Sniffles2.` (`DEL.`, `INS.`, `DUP.`, `INV.`, `BND.`).
- SNF `S2_rc4` binary format with `config.build = "2.8.1"`, protocol-4 canonicalized `sniffles.*` pickle class paths for the 7 SNF classes, and an informational top-level `"producer"` metadata object (`LagottoSV 0.2.0rc1`).
- Upstream Sniffles2 CLI flags (plus `--memory-budget` and opt-in `--bridge-decoy-splits`).

## Visual identity system

The LagottoSV mark pairs a flat geometric profile of a Lagotto Romagnolo head angled nose-down toward a diamond structural variant breakpoint on a segmented genomic coordinate track. All vector assets use four flat colors only, with no gradients, drop shadows, textures, cartoons, or DNA helix ornaments.

| Color role | Name | Hex code | Usage |
| :--- | :--- | :--- | :--- |
| Primary ink | Ink Charcoal | `#202020` | Head silhouette, left genomic track, `Lagotto` wordmark, monochrome dark mark |
| Light surface / dark-mode ink | Paper Cream | `#FAF9F6` | Light background surface, monochrome light mark |
| Accent | Truffle Ochre | `#A57B54` | Pendant ear facet, breakpoint diamond, `SV` wordmark accent |
| Secondary neutral | Slate Neutral | `#747474` | Flanking right genomic track, wordmark tagline |

### Asset inventory

All visual assets live under `assets/` in the source repository and are excluded from the installed `src/lagottosv/` wheel runtime:

- `assets/lagottosv-mark.svg`: Primary full-palette geometric mark (`128x128` viewBox).
- `assets/lagottosv-mark-mono-dark.svg`: Single-color `#202020` mark for light backgrounds.
- `assets/lagottosv-mark-mono-light.svg`: Single-color `#FAF9F6` mark for dark backgrounds.
- `assets/lagottosv-wordmark.svg`: Horizontal lockup combining the mark, `LagottoSV` wordmark, and tagline.
- `assets/lagottosv-banner.txt`: Pure-ASCII terminal banner.
