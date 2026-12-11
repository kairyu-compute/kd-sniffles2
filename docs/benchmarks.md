# kd-sniffles2 compared with upstream on two HG002 regions

kd-sniffles2 0.2.0rc1 was compared with upstream Sniffles2 2.8.1 at commit `684c7cb2f2f1d0a6dfe794617c661b1b7018c8c3`. The inputs are public GIAB HG002 Sequel II 15 kb and 20 kb PacBio HiFi alignments against GRCh38, with haplotype tags.

## The inputs contain real reads from two chromosome regions

| BAM | Read region | Alignment records | Reference length retained in the header | Called variants |
| --- | --- | ---: | ---: | ---: |
| `hg002_chr21_30m_46m.bam` | chr21:30M to 46.7M | 63,711 | 46,709,983 bp | 337 |
| `hg002_chr1_10m_20m.bam` | chr1:10M to 20M | 38,188 | 248,956,422 bp | 70 |

The BAMs contain regional read slices. Their headers and the reference FASTA retain full chromosome lengths. The chr1 row therefore does not describe calling across a whole chromosome or genome.

Both tools ran with the same inputs and `--phase --threads 4`. For example:

```sh
sniffles --input hg002_chr21_30m_46m.bam --reference grch38_chr21.fa \
  --phase --threads 4 --vcf upstream.vcf
lagottosv --input hg002_chr21_30m_46m.bam --reference grch38_chr21.fa \
  --phase --threads 4 --vcf this-build.vcf
```

The second workload substitutes `hg002_chr1_10m_20m.bam` and `grch38_chr1.fa`. A separate derivative configuration adds `--memory-budget 2G`.

## The macOS runs used less time and physical memory

Host: Apple M5 Pro, 48 GiB, macOS 27.2. Each value is the median of two measured trials, with no unmeasured warmup. The monitor sampled the process tree every 10 ms. Memory is peak physical footprint, not RSS.

| Read region | Upstream wall time | This build wall time | Upstream physical memory | This build physical memory |
| --- | ---: | ---: | ---: | ---: |
| chr21:30M to 46.7M | 4.9624 s | 2.0972 s | 3,215.53 MiB | 55.54 MiB |
| chr1:10M to 20M | 3.6475 s | 1.4594 s | 3,010.47 MiB | 48.84 MiB |

Upstream took 2.37 and 2.50 times as long and used 57.9 and 61.7 times as much peak physical memory on the respective regions.

## Linux x86-64 also improved, with a different memory measure

Host: Intel Xeon E5-1630 v3, Ubuntu 26.04.1 LTS, 30.26 GiB visible to the operating system. Each value is the median of three measured trials after one unmeasured warmup. The monitor sampled the process tree every 5 ms. Memory is proportional set size (PSS), which divides shared pages among the processes using them. PSS and macOS physical footprint measure different quantities, so compare each build with its upstream baseline within one platform.

| Read region | Upstream wall time | This build wall time | Upstream peak PSS | This build peak PSS |
| --- | ---: | ---: | ---: | ---: |
| chr21:30M to 46.7M | 9.7417 s | 3.0624 s | 257.00 MiB | 68.84 MiB |
| chr1:10M to 20M | 8.4817 s | 2.1938 s | 860.57 MiB | 62.99 MiB |

The derivative executable in the original Linux benchmark was a `kd-sniffles2` wrapper. This distribution installs the existing `lagottosv` console script.

## All 407 compared records matched after normalizing the ID prefix

For each region and configuration, the real-data check compared the first measured trial. It excluded VCF headers, normalized the initial variant ID prefix, and compared every remaining record column in order. It found zero record differences for the default build and `--memory-budget 2G`. This is a check of these records and options, not a claim that complete VCF files are byte-identical.

The independent [synthetic CI script](../tests/ci_linux_parity.py) compares retained headers while ignoring date and command headers. It also sorts read names within `RNAMES`, compares record multisets, checks the Python fallback, and tests all four combinations of upstream and derivative SNF files. Those checks cover different cases from the HG002 regional benchmark.

The [recorded measurements](benchmark-results.json) include the individual trials and hashes of the original result files. These historical performance results have not been rerun for this documentation change. Linux ARM64 performance remains unmeasured.
