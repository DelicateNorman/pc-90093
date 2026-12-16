# PC-90093: exact distance 28 for the 2,304-site affine lift

**Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)**

[Proof (PDF)](proof.pdf) · [Source](proof.md) · [Research log](log.md) · [Redacted tool records](trace/actions.jsonl)

Both physical CSS distances are **28**. The project reported a lower
bound of 26. Here are explicit witnesses and complete computations
excluding all smaller logicals, separately for both sectors. We also
give an involution exchanging the sectors and a set of 432 distinct
minimum supports on each side. This is not a count of all minimizers.

## Checking

Work from the root of a writable checkout, using Linux, Python 3.12
standard library, GCC 13.3, C++20, OpenMP and UBSan. Set the number
of threads to suit the host. The complete check used 48 workers.
Only the three data files named in [inputs.py](inputs.py) are
downloaded, with pinned SHA-256 hashes. For offline use, first place
those three files under `run/` with unchanged filenames.

```sh
export OMP_NUM_THREADS=48
python3 -B verify.py all
```

Use **all** to do the following steps, or run the named modes
individually. Modes use the same scratch files and should run sequentially.

- **upper**: regenerate and verify both inputs. Check all structural
  premises, [X](X28.txt) and [Z](Z28.txt) supports, the involution,
  the orbit spans and the constructed minimum supports. The upper
  certificate alone does not prove minimality.
- **quick**: additionally check all polygon sets and the records
  by an independent two-path join and test 144 translated endpoints
  per side at three packing depths with UBSan. Does not replay the
  full exclusion.
- **full**: quick plus both exhaustive traversals. The commands run by
  the driver are equivalent to `run/exhaust 26 3 < run/X288.in` and
  `run/exhaust 26 4 < run/Z288.in`. It compares both logs byte for byte
  with the archived versions.
- **audit**: quick plus a second traversal of every root using
  checked parity hints. This compiles [audit.inc](audit.inc) against
  the instrumented search functions via [graft.py](graft.py).
  The replay independently checks each proposed cut and omitted pivot
  entry rather than assuming the pruning routines are correct. It
  shares the search as a hint generator and uses the same compiler.
  Two deliberately broken hint producers are required to fail even
  with per-job count comparison disabled: a row repeated twice in one
  cut, and a pivot with all children dropped.

[X26.txt](X26.txt) and [Z26.txt](Z26.txt) give one record per root:
`job length index visits rejected_leaves closed_leaves ordered_sites...`.
Zero visits means immediate rejection by the stabilizer tie break. A
full 26 search must finish normally. A witness interrupts the search
with exit code 2; this is expected in discovery runs at 28. Their
first hit may depend on scheduling. [X audit](auditX.txt) and
[Z audit](auditZ.txt) are the corresponding verification counts.
The logs alone are not proofs; run the complete check above.
The 26 search and audit are specific to the stated instance,
dimensions, root lengths and cutoff. The small quotient experiments
are not part of the certificate.

Rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

## Sources and attribution

- Qingyun Qian, [#1170](https://github.com/OpenRSI-Foundation/physics-commons/issues/1170).
- Okada and Kasai, [Pair-Partition Constructions for CPM-Based Quantum LDPC Codes](https://arxiv.org/abs/2607.14091), §VII; [project page](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_20260714.html), [instance package](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/apm_pp_2304_580.tar.gz) including PROTOCOL.md §§3–4, [hashes](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/SHA256SUMS), [affine parameters](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/APM_PP_INPUT_2304_580.json), [X rows](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/HX_ROWS_2304_580.json), [Z rows](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/HZ_ROWS_2304_580.json), [X report](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/detail/certificate_W24_X.json), [Z report](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/detail/certificate_W24_Z.json).
- Hu and Zhang, [Agent Is All You Need](https://arxiv.org/abs/2612.06857), Supplement P2–P8, P15–P16. [Their code10 notes](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0014_code10/NOTE.md) and [search](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0014_code10/tools/search.cpp) describe the polygon and cut methods on a different instance.

The research trace contains selected timestamped Codex tool actions
and outputs; commands are condensed, long output excerpted and private
or unrelated data removed. The issued sources and input digests govern
the replays. Original text and data CC BY 4.0. Original code Apache-2.0.
External sources retain their own terms.
