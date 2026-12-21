# Validation records

These historical summaries identify the data behind the calibration and timing examples. The raw trees, measurements and hardware logs are outside the source distribution. The release smoke tests below check behavior on small fixtures.

## Calibration cohort

The archived analysis (`calib_38ds_report.txt`, opening counts and `4B-1`, lines 282–295) pools 24 LucaProt and 14 RVMT simulations. It counts 1,542,621 target-tree edges across depths. The following rows cover the deep tier (smaller side ≥ 5% of leaves). With 25 replicates, EBC ≥ 0.90 requires at least 23 exact occurrences.

| Selected deep edges | Count | Precision against simulated truth | Recall |
| --- | ---: | ---: | ---: |
| EBC ≥ 23/25, any SH | 147 | 95.92% | 6.69% |
| EBC ≥ 23/25, SH ≥ 0.90 | 124 | 98.39% | 5.78% |

The second row is a subset of the first. These pooled percentages describe the calibration sample. They do not estimate the probability that a particular branch is correct on another dataset.

## Timing records

The `SuperMRE (Proj20) JSON` records below give elapsed seconds inside the consensus command. They exclude alignment, tree inference and diagnostics. The reports do not establish timings for the current build.

| Archive | Leaves | Trees | Final splits | Collapsed | Elapsed seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| `real_rvmt_proj20_report.txt` | 77,510 | 25 | 76,418 | 1,089 | 0.671571 |
| `real_lucaprot_03b_proj20_report.txt` | 161,979 | 25 | 156,478 | 5,498 | 3.911296 |

Archive SHA-256 identifiers

```text
51611462579fb38e96df1239655a5262d93b2548d86795863123a609afe62cff  calib_38ds_report.txt
a1025858e3767a5f3222ed37302e9cdd1a6cacd45363315c1afc3a76db6325d5  real_rvmt_proj20_report.txt
e0f6422297d192029c291821017bff128e6e85646d817da17a93bc46912230fe  real_lucaprot_03b_proj20_report.txt
```

## Compatibility and limitations

| Component | Release baseline | Scope |
| --- | --- | --- |
| `superphylo` | 1.0.0 on Python 3.9+ | Uses the standard library at runtime |
| `supermre` and `superphylo-diag` | 1.0.0, C++17 and OpenMP | Version checks require the Python package version. Native TBE requires `superphylo-diag`. |
| SuperMUSCLE and SuperFastTree | 1.0.0 | A FASTA run needs both programs with the requested backend. Supplied MSAs bypass SuperMUSCLE. |

The calibration and timing archives are separate from user results. A diagnostic label describes a threshold on the supplied trees. Only an explicit reference comparison (`--truth`) reports accuracy against a reference.

## Checking a build

Run `bash tests/verify_release.sh cpu` with the [sibling checkouts](INSTALLATION.md#install-all-three-repositories). The script prints its temporary output directory. Keep `check.json`, `demo/work/run_config.json`, the engine logs, `supermre_stats.json` and the summary with the compiler version and host configuration. The optional `gpu` mode checks SuperMUSCLE offload and runs CUDA CTest targets. The tree determinism checks in `SuperFastTree/tests/determinism.py` require an AVX512-capable build and host.
