# The 2,304-site affine lift has distance 28

Xinglang Zhang and Zhiqing Cui

**Theorem.** In the fixed girth-eight APM-PP code of
[PC-90093, #1170](https://github.com/OpenRSI-Foundation/physics-commons/issues/1170),
with the authors' binary checks and physical qubit weight,
$$d_X=d_Z=d=28.$$
In each sector we also obtain at least 432 distinct minimum supports.
The [original index](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_20260714.html)
reports $d\ge26$. The argument below is computer-assisted and includes
a complete exclusion from scratch, without taking that bound as an axiom.

## Upper certificates and input

Sites are numbered $8u+j$ with $0\le u<288,\ 0\le j<8$.
Use the published [X rows](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/HX_ROWS_2304_580.json)
and [Z rows](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/HZ_ROWS_2304_580.json) in their given order.
The [affine parameters](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/APM_PP_INPUT_2304_580.json)
agree with every incidence: in group $g$ a site hits row
$a_{gj}u+b_{gj}\pmod{288}$, with the arrays aX, bX on X and gZ, dZ
on Z. Each matrix has three groups, each a partition into 288 rows
with one site of every type $j$ per row. Each matrix has rank 862.
Every cross intersection is even, so $k=2304-2(862)=580$.

For the two operators use these zero-based supports:

    X:    0   41   48   97  228  283  306
        341  392  432  513  699  722 1026
       1059 1078 1418 1607 1779 1797 1798
       1834 1960 1983 2023 2189 2195 2302

    Z:    3   47   62  105  137  237  310
        406  438  706  742  895  972 1155
       1214 1329 1332 1444 1557 1633 1822
       1934 2052 2079 2119 2180 2202 2212

Each meets precisely 42 rows of the opposite type in two sites
and misses the others. Appending the vector to its **own** matrix
raises its rank from 862 to 863 over $\mathbb F_2$. Thus each is
logical. These tests use the actual input supports, with no shift
or reindexing of the two witness lists.

## Symmetries and additional minimum supports

Let $T$ add 2 to $u$ at every site modulo 288. Both slopes, 1 and 145,
take an increment of 2 to an increment of 2. Thus $T$ permutes rows
in each group. We do **not** assume that adding 1 works. We also
found a sector exchange $P(u,j)=(c_j u+e_j,\pi(j))$, where
$$
\begin{aligned}
 c&=(-1,143,143,143,143,-1,-1,-1),\\
 e&=(1,31,175,148,148,164,164,1),\\
 \pi&=(7,2,1,4,3,6,5,0).
\end{aligned}
$$
Check $P^2=1$ on all sites and that the 864 X row images are precisely
the 864 Z rows. Thus $P$ is a weight-preserving bijection between
the two logical tests. We give complete computations on **both** sides.

In either sector form the 144 translates of its witness and the
144 translates of the exchanged other witness. For each such support
also include its symmetric difference with each single stabilizer
row meeting it in four sites. This preserves the logical class and
the weight. Deduplicating the resulting supports gives 432 in each
sector. Appending the translated vectors to the appropriate row
space raises its rank by 286. The matrix of binary dot products of
the X and Z translate lists has rank 284. These are direct finite
calculations in **verify.py**, function **orbit**. We count distinct
supports, not 432 different cosets. This construction need not list
every minimizer.

## A complete set of roots

Fix the sector and call the opposite rows checks, the same-type
rows stabilizers. The associated Tanner graph is bipartite on sites
and checks, with edges for incidence. There are no Tanner cycles of
length four or six. To verify this, check that no two sites share
two checks. For any two sites on a check, all their common neighbors
in the graph of sites sharing a check must be on that same check.
The two conditions are tested on both inputs. Every kernel word has
even weight by summing the check rows of a partition.

Suppose some logical weighs at most 26. Choose a minimum logical
$S$ in this sector and break ties by minimizing the number of sites
of type 0. We use three properties of this **same choice**.

1. No proper nonempty subset of $S$ has zero syndrome. Otherwise
   that subset is a smaller logical or a stabilizer that can be
   removed from $S$.
2. Each stabilizer row meets $S$ in at most four sites. At equality
   its type-0 site must be absent from $S$. Otherwise flipping the row
   decreases the weight or improves the tie break. Equivalently,
   count a selected type-0 site twice and all others once on that
   row: this count cannot exceed four. The test is monotone on
   subsets, and the chosen tie break is preserved by $T$.
3. There is a chordless cycle on $g=4,5,6$ or 7 sites, with no
   shorter cycle in the Tanner graph restricted to $S$. Here and below
   $g$ counts sites; the Tanner cycle has length $2g$.

To see the last claim, pair the selected sites on each check in any
way. This makes a simple cubic graph on $S$: there is one incident
edge per check group and no duplicated edge. With girth at least
eight the tree from both ends of an edge through three more levels
has $2(1+2+4+8)=30$ distinct vertices, since any collision gives a
cycle of length at most seven. Thus the graph has a cycle of length
at most seven. Inserting the paired checks gives a closed
nonbacktracking Tanner walk: successive edges at each site come
from different checks. Even if a check recurs there is a simple
cycle no longer than this walk. Take a shortest Tanner cycle.
Two nonconsecutive sites on it cannot share a check, since this
would give a shortcut and a shorter cycle. Conversely a chordless
cycle of at least four sites in the graph of shared checks uses
distinct checks and gives such a Tanner cycle.

The root program enumerates all these chordless cycles in the full
graph, up to common translation by $T$, rotation of the list and
reversal. The first site can be taken below 16, of least residue
modulo 16 among the sites. The program follows shared checks without
backtracking, rejects chords and returns to the start on first
adjacency. A distance-to-start test prunes only when the available
edges could not close the path even in the whole graph. Compare
root sequences lexicographically, also trying all tied starting sites
translated to that least residue. This keeps one representative.

**Independent check.** Instead of extending one path until closure,
**join.cpp** joins paths of lengths $\lfloor g/2\rfloor,\lceil
g/2\rceil$ with common endpoints, checking that the interiors are
disjoint and have no cross edge. Both halves are induced paths.
It tries every first site below 16 and normalizes the unordered
site sets by translation. All 57,755 normalized sets per sector
match the actual starting lists, with no duplicates. The ledger
checker also verifies each listed edge and nonedge.


## Admissible sites and cuts

At any node the selected set is $A$, a superset of the root. The
budget for further sites is $b=26-|A|$. The remaining part of a
target must avoid the selected and previously forbidden sites.
It must also respect the weighted stabilizer counts above and not
introduce a cycle with fewer than $g$ sites. The latter can be
tested before adding a site $v$: two different incident checks of
$v$ must not already be connected through at most $g-2$ selected
sites. In the shared-check graph this is a distance of at most
$g-3$ between the old neighbors. The search uses bit neighborhoods;
the replay uses a walk through actual check lists.

For $g\ge6$ a further restriction holds at this cutoff. If three
selected sites occur on a check, a completion needs at least four
there by parity. Around the check in the completed Tanner graph we
then have at least $4,8,16$ distinct sites in successive site layers:
each site has two other checks and each of those needs another site.
A collision through Tanner radius five gives a cycle of length at
most ten. Thus we would need at least 28 sites, impossible.
For the search through 26 forbid a third hit in these cases. The
positive tests at 28 use four-site roots, not this argument.

A check is **odd** when it meets $A$ oddly. Write $U$ for the still
admissible sites at the node. Every completion must hit each odd
check with at least one member of $U$. If the number of odd checks
exceeds $3b$, three incidences per site cannot suffice. If there
are no odd checks, the search tests the selected support against the
stabilizer span and stops this branch by property 1.

More generally let $L$ be any list of check rows whose binary sum
$D_L$ has odd overlap with $A$. Its **cut** is $D_L\cap U$,
identifying the sum with its support. Any completion must meet
this cut oddly. Consequently $h$ mutually disjoint cuts cost at
least $h$ further sites. This remains true for lists with repeated
rows and even when some cuts are empty, in which case completion
is impossible.


**Making cuts.** First pack disjoint single odd checks, recording
a reserved set of sites that contains the cuts. To find an extra cut
start with an odd row. For every reserved site in this row attach
another incident row which is even. This cancels that site in the
binary sum. In the child deal in the same way with every reserved
site except its incoming site. Thus any successful finite tree
has odd parity on $A$ and cancels every reserved site: occurrences
on reserved sites are paired along tree edges. The argument counts
occurrences, so repetitions do not invalidate it. After success,
reserve the union of the admissible sites of all the rows used, a
possibly larger set than the cut itself. Depth and scratch limits,
or failure to find a suitable row, merely abandon an attempted cut.
They do not reject the branch. The two runs use depths up to three
and four respectively.

**Branch and omit.** If the bound has not already ruled out a
completion, choose an odd row $r$. An empty admissible neighborhood
rules out completion. Otherwise for each admissible candidate $v$ on
$r$, suppose it is selected. At most one packed cut is hit. Let
$\delta$ be 1 if $v$ lies in the reserved set, 0 otherwise.
At least $h-\delta$ cuts remain odd. Each previously even row
through $v$ becomes odd. If its other admissible sites avoid the
reserved set, it supplies another disjoint cut. These additional
rows meet pairwise only at $v$ since there are no Tanner squares.
For $e$ such rows we may omit $v$ if
$$h-\delta+e>b-1.$$
Strict inequality matters.

Try the retained candidates in order. In child $i$ add candidate
$i$ and forbid the preceding candidates for the rest of that branch.
Any target extending this node includes a first retained candidate
of $r$; the corresponding child retains it as a possible target.
Induction on the remaining budget, starting at the normalized
shortest polygon, proves completeness. It is enough to retain a
minimum target with the tie break, not every minimum target.


## Checking the entire exclusion

The X computation uses Z rows as checks and X rows as stabilizers;
the Z computation reverses them. The table lists the visits of
**exhaust.cpp**, including nodes rejected immediately but excluding
roots already ruled out by the tie break.

| Sites in root | Roots per side | X visits | Z visits |
|---:|---:|---:|---:|
| 4 | 65 | 71,553,833 | 47,887,024 |
| 5 | 463 | 61,661,446 | 42,190,553 |
| 6 | 4,824 | 48,053,826 | 32,728,198 |
| 7 | 52,403 | 44,935,344 | 30,977,618 |
| Total | 57,755 | 226,204,449 | 153,783,393 |

There were no zero-syndrome leaves in either pruned tree. Each
root is listed with its ordered sites and separate totals in the
accompanying ledgers. These counts provide reproducibility checks.
The lower bound depends on the full traversal and its justification,
not just the counts.

**Full replay with checked hints.** We also ran a second traversal
(**audit.inc**). It uses the search code as a source of hints:
a proposed list of rows per cut, a pivot, and proposed children.
**graft.py** exposes the hints directly from the released program.
This shares the search heuristics but checks their conclusions.
The replay reads the physical rows independently. It keeps its own
selected sites, degrees, stabilizer counts, forbidden sites and
remaining budget. It rejects any zero syndrome, which suffices here.
It follows all the ledger roots with stride one.

For each proposed cut it tests odd parity and explicitly computes
the XOR membership bits for physical sites. An overlap is permitted
only for a site proved unavailable. A proposed omission at the pivot
must have its own justification: either the site is unavailable
or the replay proves the child inequality from the **actual** cut
bits. It drops just the cuts that contain the site and counts
additional disjoint rows independently. The replay needs no
assumption that the tree construction of a cut was implemented
correctly. It also requires every offered site to belong to the pivot
and not be forbidden or already selected.


All roots and per-root visit counts agreed. The X replay checked
3,430,745,772 cut instances and 117,731,056 omitted pivot entries;
Z checked 2,372,157,864 and 67,572,048. The replay rejected deliberate
damage to the proof stream in the test harness as described in the
README. Positive controls recovered the two weight-28 supports
after each of 144 translations and at three packing depths on each
side. Thus all smaller logicals are excluded by parity and the
two through-26 searches, and both upper bounds are attained.

## Method and provenance

- Qingyun Qian, [#1170](https://github.com/OpenRSI-Foundation/physics-commons/issues/1170);
  Okada and Kasai, [construction](https://arxiv.org/abs/2607.14091),
  §VII, and [the instance package](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/PACKAGE_README.txt).
  The original [X](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/detail/certificate_W24_X.json)
  and [Z](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/apm_pp_additions_20260817/j3_l8_p288_2304_580_ge26/detail/certificate_W24_Z.json) runs
  reported exclusions through 24.
- Hu and Zhang, [Agent Is All You Need](https://arxiv.org/abs/2612.06857),
  Supplement, particularly P2–P8 and P15–P16, and their
  [code10 search and notes](https://github.com/hongyehu/AgentQED/tree/9b904f7cbbcc7733502c8e97a350c23fd4544800/memory/entries/0014_code10).
  The polygon method, third-hit restriction and parity-cut strategy
  follow that work. Here the instance, symmetry, type-0 tie break,
  exhaustive calculations and checked replay are specific to this
  computation.
