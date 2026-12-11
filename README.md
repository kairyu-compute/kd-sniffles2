# kd-sniffles2

kd-sniffles2 finds structural variants, such as large insertions and deletions, in long-read DNA alignments. It is an independent derivative of Sniffles2 2.8.1.

## Download

Download **kd-sniffles2 0.2.0rc1**, based on upstream **Sniffles2 2.8.1**. Each archive contains a Python wheel and its license notices. Python 3.11 or later is required.

- **macOS arm64:** [Download for Apple Silicon](https://github.com/kairyu-compute/kd-sniffles2/releases/download/v0.2.0rc1/kd-sniffles2-0.2.0rc1-macos-arm64.tar.gz)
- **Linux x86-64:** [Download for Intel and AMD](https://github.com/kairyu-compute/kd-sniffles2/releases/download/v0.2.0rc1/kd-sniffles2-0.2.0rc1-linux-x86_64.tar.gz)
- **Linux arm64:** [Download for ARM64](https://github.com/kairyu-compute/kd-sniffles2/releases/download/v0.2.0rc1/kd-sniffles2-0.2.0rc1-linux-arm64.tar.gz)

See the [release page](https://github.com/kairyu-compute/kd-sniffles2/releases/tag/v0.2.0rc1) for checksums and the checks performed on each platform. This build is a prerelease.

## Quick install

Run this in a terminal on one of the three platforms above. It selects the matching archive and installs the wheel in a new Python environment.

```sh
case "$(uname -s):$(uname -m)" in
  Darwin:arm64) platform=macos-arm64 ;;
  Linux:x86_64) platform=linux-x86_64 ;;
  Linux:aarch64|Linux:arm64) platform=linux-arm64 ;;
  *) echo "No prebuilt wheel for this platform" >&2; exit 1 ;;
esac
archive="kd-sniffles2-0.2.0rc1-${platform}.tar.gz"
curl --fail --location --output "$archive" \
  "https://github.com/kairyu-compute/kd-sniffles2/releases/download/v0.2.0rc1/$archive"
tar -xzf "$archive"
python3 -m venv .venv
. .venv/bin/activate
python -m pip install "./kd-sniffles2-0.2.0rc1-${platform}/"*.whl
lagottosv --version
```

The executable remains `lagottosv` so existing pipelines keep working. The wheel also keeps its existing Python package name. Runtime dependencies come from PyPI; installation requires internet access.

## Quick run

Show the available options:

```sh
lagottosv --help
```

To call variants, provide a coordinate-sorted BAM file with a matching `.bai` or `.csi` index:

```sh
lagottosv --input sample.sorted.bam --vcf sample.vcf --threads 4
```

To also write candidates for later multi-sample calling:

```sh
lagottosv --input sample.sorted.bam --vcf sample.vcf \
  --snf sample.snf --reference reference.fa --threads 4
```

## Compared with upstream

These measurements used public GIAB HG002 PacBio HiFi BAM regions with `--phase --threads 4` on an Apple M5 Pro with 48 GiB of memory. Values are medians of two measured runs. Peak memory is the physical footprint of the process tree.

| Dataset | Upstream 2.8.1 wall time | This build wall time | Upstream peak memory | This build peak memory |
| --- | ---: | ---: | ---: | ---: |
| HG002, chr21:30M to 46.7M, 337 variants | 4.96 s | 2.10 s | 3,215.5 MiB | 55.5 MiB |
| HG002, chr1:10M to 20M, 70 variants | 3.65 s | 1.46 s | 3,010.5 MiB | 48.8 MiB |

Upstream took 2.37 to 2.50 times as long and used 57.9 to 61.7 times as much peak physical memory on these two regions. These are regional measurements, not whole-genome speedups. [Benchmark methods and the Linux comparison](docs/benchmarks.md) give the input scope, commands, memory definitions and output checks.

## Upstream, license and output checks

kd-sniffles2 is an independent derivative of [Sniffles2 2.8.1](https://github.com/fritzsedlazeck/Sniffles/tree/684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3), distributed under the [MIT License](LICENSE). It is not endorsed by or affiliated with the upstream authors. [Third-party notices](THIRD_PARTY_NOTICES.md) and [author credits](AUTHORS.md) retain the original attribution.

On the two HG002 regions above, the compared VCF records matched upstream after normalizing the variant ID prefix. The check compared every record column in order and excluded headers. It ran on the first measured trial of each workload. This does not establish identical results for every input or option.

The [Linux CI check](tests/ci_linux_parity.py) compares synthetic single-sample VCF output, the Python fallback, and all four combinations of upstream and derivative SNF candidate files. It ignores date and command headers, sorts read names within `RNAMES`, and compares record multisets. SNF files retain the upstream `S2_rc4` format and upstream class names for interchange.

## Build and platform details

The macOS wheel targets macOS 11 or later and Apple Silicon. It was tested on an M5 Pro; older Apple Silicon hardware and older macOS releases were not directly tested. Linux wheels require glibc 2.34 or later and were checked on Ubuntu 24.04 for x86-64 and ARM64. The Linux CI tests Python 3.11, 3.12 and 3.13. Linux ARM64 throughput has not been benchmarked.

Indexed BAM input uses the Rust backend. CRAM and some other modes use the Python and pysam paths. `--memory-budget` guides scheduling and is not a hard operating-system memory limit.

For a source build, use [BUILD.md](BUILD.md). Further details are in [PACKAGING.md](PACKAGING.md), [ABI_CONTRACT.md](ABI_CONTRACT.md) and [LIMITATIONS.md](LIMITATIONS.md). Some historical build notes describe the original macOS qualification; the platform scope above includes the later Linux CI.

## Cite upstream Sniffles2

Please cite the upstream work when using this build:

- Smolka, M., Paulin, L. F., Grochowski, C. M., et al. Detection of mosaic and population-level structural variants with Sniffles2. *Nature Biotechnology* **42**, 1571-1580 (2024). [doi:10.1038/s41587-023-02024-y](https://doi.org/10.1038/s41587-023-02024-y)
- Sedlazeck, F. J., Rescheneder, P., Smolka, M., et al. Accurate detection of complex structural variations using single-molecule sequencing. *Nature Methods* **15**, 461-468 (2018). [doi:10.1038/s41592-018-0001-7](https://doi.org/10.1038/s41592-018-0001-7)

Part of [Kairyu Compute](https://github.com/kairyu-compute).
