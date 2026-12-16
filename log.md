# Work log · 16 December 2026 UTC

**21:38–21:42.** Checked #1170 and earlier submissions. Read Okada
and Kasai §VII and the original instance, matrices, W24 reports and
package. All 36 listed archive digests agreed. Reconstructed all 1,728
rows from the affine constants. The earlier evidence gives 26 as a
lower bound; we did not need to assume the result of those runs.

**21:40–21:45.** Tried the half-turn invariant subcode. With shifts
reduced modulo 144 the slopes are 1; lift the binary permanent
constructions from three-by-three minors back using both sites
in each pair. All 70 choices of four blocks per sector produced
weight 48, zero opposite syndrome, rank 862 to 863. A small quotient
pilot then found weight-16 supports at period 144 (doubled to 32)
and weight 14 at period 96 (tripled to 42). The first experimental
C++ program printed witnesses then crashed while exiting its parallel
region. Switched to an atomic stop flag and normal join, reran with
ASan/UBSan, and checked the actual expanded supports directly. These
were upper probes only. Strided timing probes at 22 and 24 gave no
lower bound.

**21:41–21:48.** Read Hu and Zhang's Supplement (especially the
polygon, minimality and third-hit arguments), their code10 NOTE and
tools/search.cpp. Implemented the short-root enumeration, weighted
tie break and odd parity cuts with cancellation. Found identical
polygon counts. A pynauty probe gave an exchange of the two row
sets; fitted an affine formula and verified every image and the
involution explicitly. Pilot runs on the two sides agreed in
excluding weight 26, with no reliance on the early quotient results.

**21:48–21:51.** Compiled the release solver with
`g++ -O3 -march=native -std=c++20 -fopenmp -Wall -Wextra exhaust.cpp -o exhaust`.
With 36 threads per run, `./exhaust 28 4 < X288.in` and
`./exhaust 28 5 < Z288.in` exited 2 after printing upper witnesses.
Each had 42 double hits, 822 empty intersections and rank increment
one. Ran the full commands at cutoff 26 (packing depth 3 for X,
4 for Z). Success, X 226,204,449 and Z 153,783,393 calls, no
closures. Developed the independent meet-in-the-middle root check.
Used the equal-length orientation tie break only for even lengths;
used direct insertion sort on the bounded arrays to avoid a compiler
warning. Both sets of 57,755 roots coincided exactly.

**21:51–21:58.** Built the checked-hint traversal, using a second
representation of the physical state and direct XOR membership.
Both stride-one replays covered all ledger jobs and verified 3,430,745,772
and 2,372,157,864 cuts respectively. Tested 144 common shifts of each
witness with each of three depth limits. Rejected malformed witnesses
and broken hints. Translation plus exchange and single weight-neutral
stabilizer flips gave 432 physical supports per direction, spanning
286 dimensions per sector modulo stabilizers. The cross-pairing rank
was 284. These are not exhaustive lists of minimizers.

**21:58–22:02.** Ran `OMP_NUM_THREADS=48 python3 -B verify.py all`
on the publication copy with freshly fetched matrices. The full
logs matched byte for byte and the second traversals reproduced all
visit and cut counts. Both deliberate proof corruptions were rejected
even after disabling the visit-count comparison. Built the PDF and
verified the printed witnesses, overlap counts and table entries.
Rechecked GitHub for prior results.
