# Live registry and literature queries clear LagottoSV with zero technical collisions

This document records live, read-only technical name-clearance queries executed on `2026-11-28T01:33:04Z` through `2026-11-28T01:33:28Z` UTC across public software registries, bioinformatics directories, and scientific literature indexes (`results/validation/b8_name_clearance_raw.json`). No package names, repository slugs, domains, or trademarks were registered, reserved, published, or pushed during this check.

## Summary verdict clears LagottoSV and confirms why Truffle Engine stays an internal codename

- **`LagottoSV` (`lagottosv`)**: Zero collisions across GitHub, PyPI, Bioconda, conda-forge, Anaconda search, `bio.tools`, PubMed, Europe PMC, bioRxiv/medRxiv (Europe PMC `SRC:PPR` and Crossref `10.1101`), and Zenodo. Web search corroborated zero bioinformatics tools, repositories, or preprints using `LagottoSV` or `lagottosv`.
- **`lagotto`**: HTTP `404` on PyPI and `0` tools in `bio.tools`. Europe PMC `"lagotto" AND "structural variant"` returns `3` veterinary genetics papers studying Lagotto Romagnolo dogs rather than software tools.
- **`truffle` (explicit collision confirmed)**: `truffle` already exists on PyPI (`HTTP 200`, `truffle 0.1.dev0`, "Code search, documentation aid, code visualizer") AND in peer-reviewed human genetics software (`PubMed PMID 31178127`, Dimitromanolakis et al., *Am J Hum Genet* 2019: `TRUFFLE`, fast Identity-By-Descent segment detection software). Therefore, **`Truffle Engine` is strictly an internal engineering codename** for `lagottosv._native` and must never be used as a public package name, CLI executable, repository slug, or standalone release brand.

**Scope and legal disclaimer:** API, registry, and literature non-hits establish technical namespace clearance as of `2026-11-28T01:33Z` only. They do not constitute a trademark search, domain availability check, or legal opinion.

## Live HTTP API query log records exact UTC timestamps, URLs, and responses

All 20 queries below were executed directly via Python `urllib.request` and archived verbatim as `b8_name_clearance_raw.json` in the release validation logs:

| Registry / Index | Query target | UTC Timestamp | Exact URL | HTTP Status | Result Summary | Assessment |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| GitHub Repo Search | `lagottosv` | `2026-11-28T01:33:04Z` | `https://api.github.com/search/repositories?q=lagottosv` | `200` | `total_count: 0`, `items: []` | Clear |
| GitHub Repo Search | `lagotto structural variant` | `2026-11-28T01:33:05Z` | `https://api.github.com/search/repositories?q=lagotto+structural+variant` | `200` | `total_count: 0`, `items: []` | Clear |
| GitHub Account / Owner | `lagottosv` | `2026-11-28T01:33:06Z` | `https://api.github.com/users/lagottosv` | `404` | `Not Found` | Clear |
| GitHub Repo Slug | `lagottosv/lagottosv` | `2026-11-28T01:33:07Z` | `https://api.github.com/repos/lagottosv/lagottosv` | `404` | `Not Found` | Clear |
| PyPI JSON API | `lagottosv` | `2026-11-28T01:33:07Z` | `https://pypi.org/pypi/lagottosv/json` | `404` | `Not Found` | Clear |
| PyPI JSON API | `lagotto` | `2026-11-28T01:33:07Z` | `https://pypi.org/pypi/lagotto/json` | `404` | `Not Found` | Clear |
| PyPI JSON API | `truffle` (collision test) | `2026-11-28T01:33:07Z` | `https://pypi.org/pypi/truffle/json` | `200` | `truffle 0.1.dev0` ("Code search, documentation aid, code visualizer") | **Collision confirmed** |
| Anaconda / Bioconda | `bioconda/lagottosv` | `2026-11-28T01:33:08Z` | `https://api.anaconda.org/package/bioconda/lagottosv` | `404` | `"lagottosv" could not be found` | Clear |
| Anaconda / conda-forge | `conda-forge/lagottosv` | `2026-11-28T01:33:08Z` | `https://api.anaconda.org/package/conda-forge/lagottosv` | `404` | `"lagottosv" could not be found` | Clear |
| Anaconda Global Search | `lagottosv` | `2026-11-28T01:33:09Z` | `https://api.anaconda.org/search?name=lagottosv` | `200` | `0` packages (`[]`) | Clear |
| `bio.tools` API | `lagottosv` | `2026-11-28T01:33:09Z` | `https://bio.tools/api/tool/?q=lagottosv&format=json` | `200` | `count: 0`, `list: []` | Clear |
| `bio.tools` API | `lagotto` | `2026-11-28T01:33:10Z` | `https://bio.tools/api/tool/?q=lagotto&format=json` | `200` | `count: 0`, `list: []` | Clear |
| `bio.tools` API | `truffle` | `2026-11-28T01:33:11Z` | `https://bio.tools/api/tool/?q=truffle&format=json` | `200` | `count: 0`, `list: []` | Not indexed in `bio.tools` (collides in PubMed/PyPI) |
| PubMed E-utilities | `lagottosv` | `2026-11-28T01:33:11Z` | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=lagottosv&retmode=json` | `200` | `count: 0`, `idlist: []` | Clear |
| PubMed E-utilities | `TRUFFLE[Title] AND IBD` | `2026-11-28T01:33:12Z` | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=TRUFFLE%5BTitle%5D+AND+IBD&retmode=json` | `200` | `count: 1`, `PMID: 31178127` (Dimitromanolakis et al., 2019, TRUFFLE IBD software) | **Genomics collision confirmed** |
| Europe PMC REST API | `lagottosv` | `2026-11-28T01:33:13Z` | `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=lagottosv&format=json` | `200` | `hitCount: 0` | Clear |
| Europe PMC REST API | `"lagotto" AND "structural variant"` | `2026-11-28T01:33:13Z` | `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22lagotto%22+AND+%22structural+variant%22&format=json` | `200` | `hitCount: 3` (all canine Lagotto Romagnolo breed genetics articles; zero software tools) | Clear |
| Europe PMC Preprints | `lagottosv AND SRC:PPR` (bioRxiv/medRxiv) | `2026-11-28T01:33:28Z` | `https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=lagottosv+AND+SRC:PPR&format=json` | `200` | `hitCount: 0` | Clear |
| Crossref bioRxiv/medRxiv | `lagottosv` (`prefix:10.1101`) | `2026-11-28T01:33:27Z` | `https://api.crossref.org/works?query=lagottosv&filter=prefix:10.1101&rows=5` | `200` | `total-results: 0`, `items: []` | Clear |
| Zenodo REST API | `lagottosv` | `2026-11-28T01:33:25Z` | `https://zenodo.org/api/records?q=lagottosv` | `200` | `hits.total: 0` | Clear |

## Corroborating web searches confirm no unindexed LagottoSV bioinformatics tool exists

Two live web searches (`2026-11-28T01:33Z`) corroborated the API findings:

1. Query `"LagottoSV" OR "lagottosv" bioinformatics OR github OR biorxiv`: returned zero matching bioinformatics tools, repositories, or preprints.
2. Query `"TRUFFLE" IBD genomics software Dimitromanolakis`: confirmed `TRUFFLE` (Dimitromanolakis, Paterson, and Sun, *American Journal of Human Genetics*, 2019, `PMID 31178127`) as an established genomics software package for un-phased Identity-By-Descent segment detection from whole-genome VCF files, reinforcing the decision to keep `Truffle Engine` strictly internal and never expose `truffle` as a public distribution or CLI name.
