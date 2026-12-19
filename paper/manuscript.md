# Generator Numeration: Exact Queries Without Full Genome Decompression

Kirill Osipov[^1]

18 December 2026

## Abstract

Can a genome archive compare copied bases without recovering either letter? Generator Numeration (GNC) answers this zero-decode query by comparing substitution masks at unique, callable root coordinates. For bottom-$s$ sketches, we prove that counts, local updates and the smallest $s+D$ distinct root hashes (or all if fewer) suffice when edits affect $D$ window starts. With warm caches, direct sketching was faster and used less peak memory than full reconstruction on local plant panels and assemblies. On a hosted runner, direct sketching used less peak memory on both plant assembly collections, while reconstruction was faster. Indexed interval batches on whole fly assemblies ran faster than AGC on both hosts. Native round trips preserved the input bytes. Local seed extension recovered more coordinates across variable gaps in held-out simulations. Recall varied widely across withheld mammalian alignments, so we report callable length alongside identity.

**Keywords:** generator numeration, zero-decode queries, genome archives, carrier sets, rooted provenance, bottom-$s$ sketches.\
**2020 MSC:** 68P30, 68P20, 92D20.

## Introduction

Suppose two records copy a callable root position exactly once. One copy carries a substitution and the other retains the root state. Their oriented symbols differ even if we never read the root base. Reporting the two letters requires more information. Generator Numeration represents each record by instructions that generate it from literals, earlier sequence or a shared root and grouped edits. The query determines which instruction fields must be read.

##### Prior work.

Related assemblies share long blocks and sparse differences (Nurk et al. 2022; Liao et al. 2023). MBGC exploits forward and reverse-complement matches (Grabowski and Kowalski 2022), AGC supports retrieval and updates (Deorowicz et al. 2023), and GDC 2 targets related collections (Deorowicz et al. 2015). Other size and throughput trade-offs include NAF, JARVIS3, FFC and general-purpose compression (Kryukov et al. 2019; Sousa et al. 2024; Grabowski et al. 2026; Ziv and Lempel 1977; Collet and Kucherawy 2021). Relative Lempel--Ziv representations support compressed retrieval and direct pattern search (Kuruppu et al. 2010; Navarro 2021). PBWT indexes aligned haplotypes (Durbin 2014). GQT, GTC and GBC support compressed genotype retrieval or analytics (Layer et al. 2016; Danek and Deorowicz 2018; Li et al. 2023). Bifrost indexes coloured graphs (Holley and Melsted 2020), and PanGenie uses pangenome $k$-mers for genotyping (Ebler et al. 2022).

##### Main results.

We ask which comparisons survive the loss of absolute base labels and how much of a root sketch survives local edits. Theorem [3.1](#thm:strand) gives exact rooted comparisons from copy provenance and substitution masks on callable coordinates. Theorem [4.1](#thm:carrier) proves when a shared root prefix suffices for exact sketches and gives the bounds for the carrier queries. Section [5](#sec:evaluation) tests these results against reconstruction, measures indexed access and checks coordinate recovery independently of symbol recovery.

<a id="sec:archive"></a>

## Archive representations and preliminaries

### Notation and preliminaries

All internal coordinates are zero-based and intervals half-open. Let $\mathcal A=\{\mathrm{A,C,G,T}\}$, $\mathcal A_N=\mathcal A\cup\{\mathrm N\}$ and $\overline b$ denote the Watson--Crick complement on $\mathcal A$; N and other noncanonical bytes are left unchanged by the implementation's complement table. For a word $w$, $\operatorname{rc}(w)$ reverses the order and complements each symbol. Use $\beta(\mathrm A,\mathrm C,\mathrm G,\mathrm T)=(0,1,2,3)$, so $\beta(\overline b)=\beta(b)\mathbin{\mathrm{xor}}3$. A record is a sequence, not necessarily a genome or a phased individual.

Write $X_0,\ldots,X_{M-1}$ for ordered records of lengths $\ell_i$, $N=\sum_i\ell_i$, $R=X_0$ for the root and $L=\ell_0$. Mode 2 requires $\ell_i=L$. At the $S$ variable columns, group $g$ assigns each nonroot allele $(p,a)\in I_g$ to a nonempty carrier set $C_g\subseteq\{1,\ldots,M-1\}$. Groups at a column are disjoint. Across $G$ groups there are $J=\sum_g|I_g|$ items and $H=\sum_g|C_g|$ memberships. Row $i$ has $P_i=\sum_{g:i\in C_g}|I_g|$ patches and $P=\sum_iP_i$. Sample masks occupy $W=\lceil M/64\rceil$ words, or $W_-=\lceil(M-1)/64\rceil$ without the root. Let $C_{\rm arc}$ and $R_{\rm raw}$ denote archive and inflated panel bytes, and $T_Z,S_Z$ Zstandard time and scratch space.

A structural parse uses $B$ operations including terminators, $E$ substitutions, $T$ literals and arena cap $A_{\max}$. Search uses a length-$q$ pattern, mismatch budget $d$ and $Q$ surviving offsets. Sketches use $n_w=L-k+1$ windows for $k\le L$ and capacity $s$. We write $L_c=|\mathcal C|$ for common callable length and $\oplus$ for XOR. Coding logs are binary, regression and distance logs natural. MB is decimal and MiB is $2^{20}$ bytes.

### Archive and integrity

The versioned wrapper records magic, version, compatibility flags, length-delimited extensions, payload length and an optional CRC32. Unsigned integers use LEB128, signed deltas use zigzag. A seek table is optional. The CRC checks encoded bytes. The `verify` command reconstructs content for SHA-256. Canonical archives retain ordered normalized sequences. Native archives preserve decompressed FASTA bytes and basenames, excluding directory structure and gzip framing. The byte grammar is in `FORMAT.md`.

<a id="fig:architecture"></a>

![Structural queries follow copies. Panel queries use a root and grouped patches. Mode 3 preserves file layout with either core.](figures/architecture.png)

Structural queries follow copies. Panel queries use a root and grouped patches. Mode 3 preserves file layout with either core.

### Byte-exact FASTA

Mode 3 wraps either core with filenames, headers, line layouts and case information. The native carrier layout stores one structural root and the remaining rows as patches. It asserts no alignment. The `cf --max` encoder compares complete archives at mismatch penalties 6 and 3 and, when eligible, a carrier alternative. Ties favor the earlier trial. Penalty 3 was chosen during development on toad mitochondria. Toad is a development dataset for that comparison.

### What zero-decode means

A direct query avoids reconstructing the cohort. Structural comparisons read copy instructions, substitutions and literal exceptions for callability. They count relative allele classes without reading packed ACGT codes. Reporting letters requires the codes too. A panel query can unpack one shared root and read carrier groups. All paths may decompress metadata and emit requested sequences.

<a id="tab:paths"></a>

**Table 1.** Data needed by representative operations. The strict option permits direct and packed access. Alignment and callability rules still apply.

| Operation | Structural core | Carrier panel |
|:--------------------------------|:-----------------|:---------------|
| Lengths, QC, graph topology | Direct | Direct |
| Coverage, distances, relative allele counts | Direct on rooted sites | Direct on columns |
| Search, sketches, base counts and N runs | Packed symbols | Direct |
| VCF, consensus and window GC | Packed root | Direct |
| Subset of 2--1,024 rows | Packed output | Direct |
| Intervals and graph sequence | Packed symbols | Direct |
| Full recovery and content verification | Reconstruction | Reconstruction |

The flag `--zero-decode` enforces this contract at run time. Two all-literal records can have identical instruction streams and different sketches. No algorithm using those instructions alone can answer every exact sequence query.

<a id="sec:structural"></a>

## Structural copies and rooted coordinates

### Copy instructions and direct intervals

A bounded arena $A$ admits the first record incrementally and later records at their ends if they fit. An operation emits a literal span, a forward or reverse-complement copy with optional substitutions, or a tandem repeat from an earlier period in the same row. The substitution stream stores counts, gaps and relative codes $c$. The following table gives the emitted symbol $\phi(b,c)$ for source symbol $b$ in output orientation. $$
\begin{array}{c|ccc}
b&0\ (\mathrm{Ts})&1\ (\mathrm{Tv1})&2\ (\mathrm{Tv2})\\\hline
\mathrm A&\mathrm G&\mathrm C&\mathrm T\\
\mathrm C&\mathrm T&\mathrm A&\mathrm G\\
\mathrm G&\mathrm A&\mathrm T&\mathrm C\\
\mathrm T&\mathrm C&\mathrm G&\mathrm A
\end{array}
$$ Only distinct ACGT symbols admit edits. For relative queries the first record defines coordinates and later literals are unanchored. For absolute symbols, fragments track literal offsets, strand and composed edits. Tandems reference their motif.

`pack` preserves decompressed FASTA bytes and selects the smaller eligible archive without asserting alignment. Structural literals occupy two bits each plus exceptions. A bitmap and rank locate exceptions. No sketch is stored.

##### Recovering copies from pending literals.

A seed can fail the compression score yet identify a useful root span. For each pending literal we retain nonoverlapping exact words with one root hit among the probes. From each unprocessed hit we extend independently in both directions. Each 128-base window must be canonical, and its match count must exceed both 64 and the most frequent query symbol count. We check a full window at an edge and retreat one window beside failure.

A run needs two disjoint exact words, including words skipped by sparse probing. Long exact copies from nonroot records leave half a seed literal at exposed internal breaks to limit error propagation. Accepted runs use ordinary copies and relative substitutions. These tests are heuristic. Short gaps may escape detection. Old archives retain their original coordinates.

##### Independent scans.

For $k\le31$ we index each record's stream offsets, copy predictors and arena extent. We build fragment maps in order only for records admitted to the arena. Every later copy is confined to this set. A remaining row can therefore stream its instructions independently, carrying the rolling word across runs and repeating its last symbol for period-one tandems. By induction on instructions this yields the same windows as reconstruction. A partially admitted first row, longer tandem periods or longer words use the sequential packed reader. Fragment storage can exceed the reconstructed size.

##### Indexed intervals.

For structural cores, `pack --index` allows 512 MiB of prior bases and budgets two eight-byte descriptors per literal split. Blocks of at most 64 spans predict two source positions. On a continuous diagonal we pack four XOR masks per byte when that saves space. Binary search by block end and a bounded scan locate a range in the existing packed literals. Short-word sketches stream the same spans. We verify the archive separately since interval commands skip a full CRC scan.

For mapped CLI batches we discourage speculative reads when the request count is below the number of complete 128 KiB windows in the archive. This is a fixed estimate of read-ahead cost. It does not depend on sequence content.

### Callable coordinates and query semantics

##### Rooted ancestry, pairwise cores, and missing-data policies.

For pattern search, `--search-policy literal` (default) compares uppercased bytes, including N and IUPAC letters literally. The separate `iupac` query policy uses four-bit sets (U=T, N=ACGT; non-IUPAC bytes have empty sets), and a mismatch is an empty intersection, not merely a different byte. For reverse-strand search and PCR, reverse-complement the query under the same policy. Invariant columns are compared by the selected rule; variable columns use the union of all compatible allele bitplanes. This policy is independent of population callability: the default `acgt` policy calls only ACGT; `exact` compares bytes (five symbols in Mode 2); `iupac` excludes N and non-IUPAC bytes, retaining other IUPAC symbols with compatibility defined by intersection of four-bit masks. Mode 2 admits only ACGTN, so `iupac` and `acgt` have the same behavior there. In structural cores, noncanonical bytes in a rooted equivalence class are inherited unchanged, not independently aligned IUPAC alleles. Root coordinate callability is obtained from the literal exception stream and a second symbolic tape of Boolean run lengths. It propagates missingness in emission order, using the same arena admission, reverse slices and periodic tandems as the decoder; no literal BMA symbols are read. Substitution edits on a valid archive affect only canonical bases and do not change callability.

For structural cores, assign emitted positions descriptors $(p,\sigma,x)$ or unknown $\bot$, with root coordinate $p$, strand $\sigma\in\{-1,1\}$, and root-oriented XOR mask $x\in\{0,1,2,3\}$ (Theorem [3.1](#thm:strand)). Let $\mathcal U_i$ be the set of uniquely represented, callable root coordinates for record $i$. For Mode 2 let $\mathcal U_i$ be the callable columns in row $i$, with no uniqueness ambiguity. The population-wide common set is $\mathcal C=\bigcap_i\mathcal U_i$; pair cores are $\mathcal C_{ij}=\mathcal U_i\cap\mathcal U_j$. The `coverage` output provides $|\mathcal C|$ and every $|\mathcal U_i|$ separately. By default population summaries use $\mathcal C$. Mode 2 also permits a selected-record core for $F_{ST}$ and association tests.

Write $c_{ij}=|\mathcal C_{ij}|$. The directional fractions are $f_{i\mid j}=c_{ij}/\ell_i$ and $f_{j\mid i}=c_{ij}/\ell_j$ for nonempty records. The default gate uses $f_{ij}=\min(f_{i\mid j},f_{j\mid i})=c_{ij}/\max(\ell_i,\ell_j)$, requiring $c_{ij}>0$ and $f_{ij}\ge\tau_{\rm cov}$ (default $0.10$). An optional `--containment-coverage` instead gates by the larger directional fraction; it is not whole-genome equivalence. `ani` and `dist` accept `--pair-coverage` to export joint callable counts, both fractions and definedness for every pair. Zero overlap is always undefined. The legacy projection is available for historical semantics, not for biological inference.

##### Distance and downstream summaries.

For each defined pair, $d_{ij}$ counts incompatible symbols on $\mathcal C_{ij}$ in Mode 2 and unequal root-oriented masks there in structural cores. Conditional identity is $100(1-d_{ij}/c_{ij})$. It need not agree with an independent alignment-based ANI estimator (Jain et al. 2018). Pair-specific cores can violate the triangle inequality. Neighbor joining (Saitou and Nei 1987) therefore uses $\mathcal C$ and returns an unresolved star if any pair fails the two-sided coverage gate. Single linkage uses connected components of defined edges, with undefined diameters for components containing an incomparable pair.

The frequency spectrum folds nonmajor counts. Diversity and neutrality statistics (Watterson 1975; Tajima 1989), Hudson-style $F_{ST}$ (Hudson et al. 1992) and allele-wise tests with false discovery rate adjustment (Benjamini and Hochberg 1995) condition on the specified callable set. The query supplement gives all estimators, selection rules and degenerate cases. The archive alone cannot establish sample independence.

### Callable-core sufficiency and parse dependence

<a id="thm:strand"></a>

**Theorem 3.1** (Transitive root-oriented substitution and callable-core sufficiency). *On every valid structural archive with representable root coordinates, symbolic propagation yields exact root-oriented equality classes on $\mathcal C$. It accounts for any finite chain of forward and RC copies, substitutions (including reversions), and tandem duplication. The set $\mathcal C$ is exactly the set of root coordinates represented once in every record by the encoded provenance and callable under the selected policy. Operations, substitutions and literal exceptions determine distances and relative allele counts on this set without reading packed ACGT literals.*

*Proof.* The substitution table is $\beta(\phi(b,c))=\beta(b)\oplus\mu_c$ with $(\mu_0,\mu_1,\mu_2)=(2,1,3)$. Each nonzero mask is a bijection without fixed points. Complement is XOR by three, which commutes with every $\mu_c$; in particular $\overline{\phi(\overline b,c)}=\phi(b,c)$.

Induct on the emitted position order (and equivalently the decoder's operation order). A root byte defines its own coordinate with orientation $+$ and mask zero; the root's self-compression changes neither descriptor nor interpretation. A nonroot literal has no encoded root ancestry. For a known source at $p$, let $b=R[p]$; if $b$ is canonical its emitted base index is $\beta(b)\oplus x\oplus3\mathbf1[\sigma=-1]$. A forward copy preserves this, an RC copy reverses order and toggles $\sigma$, and applying code $c$ adds $\mu_c$ to $x$ by XOR. Two equal edits cancel, and two different edits compose to the third. For a noncanonical root byte, valid archive copies preserve the byte (complement is identity there) and no SNP can act on it. Unknown sources remain unknown. A tandem references an earlier emitted byte, so the same induction applies even to overlapping periods. The symbolic fragment stores strand independently of coordinate stride: a repeated one-base motif has stride zero but retains its strand, including after reverse copying. Optional `coverage --provenance` exports half-open emitted intervals, initial root coordinate, signed stride, strand and XOR mask (NA for unknown ancestry), providing a testable mapping without literal decoding. Admission to the symbolic arena has the identical length and cap test as the real decoder, per operation for root, per record thereafter; hence every source descriptor is addressed exactly as in the actual decoder. This completes the induction.

For callability, induct in the same operation order on a separate Boolean tape and its arena. A literal interval of the two-bit stream is canonical except at decoded exception positions, whose byte determines the Boolean value. A forward or reversed copy pulls back the same Boolean values because the implemented complement preserves membership of both callable and missing sets. A valid SNP acts only on ACGT, preserving callability. A tandem repeats the exact preceding motif, including any mixture of missing and callable positions; overlapping repetitions repeat the period by induction. Root operations join the Boolean arena if and only if the corresponding decoder operation is admitted, so arena offsets cannot be confused with root coordinates. Coalescing adjacent equal Boolean values does not change the tape. This establishes exact root missing intervals, including chained copies and skipped admissions. As every rooted noncanonical byte is inherited unchanged, intersecting each record's unique ancestry with the complement of the root missing intervals is necessary and sufficient for its callable root set.

A known fragment of positive length and stride $\pm1$ contributes one to multiplicity at each coordinate of its root interval; a stride-zero fragment contributes its length at one coordinate. Insert signed events at the ends of these intervals, sort and sum them. The running count equals $m_i(p)$ by additivity, so the intervals with count one are exactly the uniquely represented coordinates. Subtract the root missing intervals before their intersection to obtain precisely $\mathcal C$. On that set, comparing equal XOR masks is equivalent to comparing root-oriented bytes, because XOR with a fixed base is bijective, while noncanonical root bytes have only zero masks. Under the default ACGT policy a missing or ambiguous byte cannot enter this set; under exact comparison it can. Extract nonzero masks by intersecting their fragments with $\mathcal C$; zero masks there are genuine inherited reference states. Counts and predictions follow deterministically. This proves the claimed abstraction, not a statement about homology outside the encoding.

For complexity, the Boolean tape contributes its traversed/generated run complexity and the exception-stream scan; a mixed periodic motif can expand to linearly many runs. Let $F_i$ be the number of interval fragments traversed or generated for record $i$, including intermediate slices, and $F_A$ the peak number resident in the symbolic arena. Sweeping costs $O(F_i\log(1+F_i))$ per record; merging intersections is linear in their interval counts. Storing retained changed fragments and enumerating the $Z$ nonzero calls on the common core adds output-sensitive time and space. Binary searches locate slices and intersections. In particular fragmented or long-period tandem archives can require many fragments; no universal sublinear worst-case bound is asserted. For $S_c$ variable common-core positions, a common-core distance loop takes $O(M^2(1+S_c))$ time. Pairwise cores are computed by intersections of the two interval lists; each pair then merges their two sorted variant lists and queries membership in its core by binary search. This requires work summed over pairs and $O(M^2)$ output space beyond fragments and calls, not a bound in terms of global-core variation alone. The implementation never constructs the complete sequence matrix for these queries. ◻

<a id="prop:invariance"></a>

**Proposition 3.2** (Representation dependence, monotonicity, and pairwise-core stability). *Let $\mathcal X=(X_0,\ldots,X_{M-1})$ be a sequence collection and let $\Pi,\Pi'$ be two valid structural parses of $\mathcal X$ (possibly under different heuristic thresholds or record permutations). Then:*

1.  **Parse-invariant quantities:** For fixed ordered records, decoded sequences and canonical content SHA-256 are parse invariant. Under a record permutation, decoded sequences and sketches permute accordingly, and record-length QC statistics ($N_{50},L_{50},\mathrm{auN}$) are unchanged; ordered content SHA-256 need not be unchanged.

2.  **Monotonic population core:** Appending a record $X_M$ to an existing archive without altering earlier parses shrinks the population-wide common core monotonically: $\mathcal C^{(M+1)}=\mathcal C^{(M)}\cap\mathcal U_M\subseteq\mathcal C^{(M)}$. In particular, if $\mathcal U_M=\emptyset$, the new common core is empty. Biological unrelatedness alone does not logically imply this hypothesis.

3.  **Pairwise-core stability under record addition:** Under the same prefix-preserving append, for any existing pair $0\le i<j<M$, the pairwise callable core $\mathcal C_{ij}=\mathcal U_i\cap\mathcal U_j$, callable fraction $f_{ij}$, pairwise distance $d_{ij}$, and conditional identity $100(1-d_{ij}/c_{ij})$ where defined are strictly invariant to appending $X_M$ (even if $X_M$ is completely unrelated).

4.  **Root-order dependence:** Changing the root $X_0$ changes the coordinate system $[0,\ell_0)$ and may change $|\mathcal U_i|$ by unanchored insertions or repeats; conditional identity and definedness may change.

*Proof.* (1) Follows directly from lossless sequence reconstruction and determinism of canonical $k$-mer hashing. (2) Since $\mathcal C^{(M+1)}=\bigcap_{i=0}^{M}\mathcal U_i=\mathcal C^{(M)}\cap\mathcal U_M$, monotonicity is immediate, and $\mathcal U_M=\emptyset$ implies $\mathcal C^{(M+1)}=\emptyset$. (3) Because the symbolic arena admission of records $0,\ldots,M-1$ depends only on preceding records, appending $X_M$ leaves $\mathcal U_i$, $\mathcal U_j$, and all root-oriented masks $a_i(p),a_j(p)$ on $\mathcal C_{ij}$ unchanged. (4) Changing $X_0$ alters which homologous regions appear in the root backbone and arena, making structural coverage parse-dependent. No uniform stability across arbitrary re-encodings is asserted. ◻

<a id="sec:carrier"></a>

## Carrier panels and exact sketches

### Carrier groups and alignment

Automatic selection screens equal-length ACGTN records for variation and displacement. Equal lengths alone cannot establish homology. The `--aligned` flag asserts shared substitution coordinates. Alignment-dependent commands require this assertion or an explicit override.

For each alternative $a\ne R[p]$, group equal nonempty sets $C(p,a)=\{i>0:X_i[p]=a\}$. Each group stores its mask and sorted position--allele pairs. To extract rows $i_0,\dots,i_{t-1}$, use $X_{i_0}$ as the new root. At each variable column, read the carrier assignments and regroup the selected indices by their symbols relative to this root. Invariant columns pass through unchanged. This gives exactly the ordered selection, including duplicates, using one column at a time. The output inherits the alignment assertion.

### Direct panel bottom-$s$ sketches

For $1\le k\le31$, each valid ACGT window $w=X_i[j:j+k]$ contributes $$
f_k(w)=\sum_{a=0}^{k-1} \beta(w[a])4^{k-1-a},\quad
u_k(w)=\min(f_k(w),f_k(\operatorname{rc}(w))),\quad h(w)=\operatorname{SplitMix64}(u_k(w)).
$$ Invalid windows (any N/non-ACGT) contribute nothing. SplitMix64 is the permutation on unsigned 64-bit words: add 0x9e3779b97f4a7c15, xor with right shift 30 and multiply by 0xbf58476d1ce4e5b9, xor with shift 27 and multiply by 0x94d049bb133111eb, then xor with shift 31; all operations modulo $2^{64}$. The sketch $B_i$ is the sorted smallest $\min(s,|\mathcal H_i|)$ distinct hashes in set $\mathcal H_i$ of valid windows. For $k>31$ we replace radix 4 with the odd SplitMix64 increment above and work modulo $2^{64}$. Two cursors add and remove symbols, using the modular inverse to shift the reverse word. Fingerprints can collide. Long windows use a direct scan on both cores. The panel prefix below is temporary query state for $k\le31$.

##### Certified root prefix.

For each record sort its patches and merge the affected intervals of window starts. A patch at $p$ affects $[\max(0,p-k+1),\min(p,L-k)]$ inclusive. Their union has size $D_i=A_i\le\min(n_w,kP_i)$. Each lost root hash consumes at least one affected start. For sparse records $\mathcal B$ retain up to $b(\mathcal B)=\min(n_w,s+\max_{i\in\mathcal B}D_i)$ distinct root hashes with multiplicities, taking the empty maximum as zero. A max heap evicts the largest key when a smaller one arrives. Once full, its cutoff only decreases, so all final counts are complete. Let $\zeta$ be the largest retained hash if truncated and $2^{64}-1$ otherwise.

The planner and executor each gather one record at a time, reusing a patch vector. Reject overlapping assignments. Within merged intervals scan the root and patched symbols with rolling words and $k-1$ warm-up positions. Subtract old valid hashes and add new valid hashes up to $\zeta$. Sort and coalesce these events into signed counts $\Delta_i$. Merge with the root prefix and emit the first $s$ keys with positive counts. Theorem [4.1](#thm:carrier) proves sufficiency even when the last occurrence of a key disappears.

##### Hybrid per-record planning.

Let $\mathcal V=\{i>0:P_i>0\}$ and $s_0=\min(s,n_w)$ for valid parameters. For $x\ge0$ write $\lambda(x)=\lceil\log_2(1+x)\rceil$. Define the explicit planning score $$
\begin{aligned}
c&=L(1+\lambda(s_0)),\\
w_i&=D_i(1+4\lambda(2D_i)),\\
\Psi(\mathcal B)&=L(1+\lambda(b(\mathcal B)))+\sum_{i\in\mathcal B}w_i\\
                 &\quad+(|\mathcal V|-|\mathcal B|)c,\\
\Psi(\emptyset)&=(1+|\mathcal V|)c.
\end{aligned}
$$ The score omits sorting and output costs common to all splits. Sort $\mathcal V$ by $D_i$, breaking ties by record index. Evaluate each prefix including the empty one by accumulating $w_i$. Choose the earliest minimum. We set the event-sorting weight to four after a diagnostic run. The score models work.

Outside the selected prefix, merge each active record's sorted patches with the root and stream the resulting bytes into a rolling hash and size-$s_0$ heap. An empty prefix uses the same heap for the root. Identical records reuse its sketch.

For two archives the same extractor runs independently. Following the bottom-union estimator in Ondov et al. (2016), take $V=\operatorname{bottom}_s(B_i\cup B_j)$, $I=|V\cap B_i\cap B_j|$; output $\widehat{J}=I/|V|$. Containment outputs are $|B_i\cap B_j|/|B_i|$ and $|B_i\cap B_j|/|B_j|$ (sketch overlap fractions, not unbiased full-set containment). Distance is $D_{\rm mash}=\max(0,-\ln(2\widehat J/(1+\widehat J))/k)$ for positive $\widehat J$, otherwise 1, and estimated identity $\max(0,100(1-D_{\rm mash}))$. When either set is empty, the comparison has no estimable similarity: Jaccard, both overlap fractions, distance and identity are NA, and the defined-pair indicator is zero. Summaries average only defined pairs and report their count. Both archives must permit direct access for a strict comparison.

##### Search output.

The hit cap limits stored positions in Mode 2 and record-position pairs elsewhere. Counts include every occurrence. Equivalent reverse-complement masks count once, distinct orientations separately. Primer-hit storage remains output-sensitive.

### Exactness and complexity

<a id="thm:carrier"></a>

**Theorem 4.1** (Carrier kernels, exact queries and hybrid sketch planning). *For every valid Mode-2 substitution panel, carrier groups determine all columns uniquely. Mask/position/count storage before optional entropy coding costs $$
O\bigl(GM+G\log(1+J)+J\log(1+LG/J)\bigr)
$$ bits (the final term is zero for $J=0$), plus $O(L+J)$ for the packed root and alleles. For any constant-time symmetric pair kernel, the complete sum over columns factors through single-group and co-position corrections. In particular jointly callable lengths and conditional Hamming counts are computed in expected time $O(L+J+MH+U+M^2)$ and space $O(L+J+H+M^2)$ words, where $U$ is the number of cross-group carrier products defined below. The same bound holds on a specified common-core mask. Bit-parallel search requires $O(q\lceil(L-q+1)/64\rceil+QqW+\mathrm{hits})$ word operations after preparing column masks, for $0\le d\le2$ and $q\le L$; otherwise $q>L$ gives an empty result.*

*For valid sketch parameters $1\le k\le\min(31,L)$ and $s>0$, the hybrid algorithm returns exactly the reconstructed records' bottom-$s$ hash sets. With $\mathcal V$, $D_i$, $b(\mathcal B)$ and $\Psi$ defined above, its planner achieves $$
\Psi(\mathcal B_*)=\min_{\mathcal B\subseteq \mathcal V}\Psi(\mathcal B).
$$ Its expected running time including output is bounded by $$
O\left(H+M\log(1+M)+Ms_0+
      \sum_{i=1}^{M-1} P_i\log(1+P_i)+\Psi(\mathcal B_*)\right).
$$ The working space including representation and output is $$
O\left(L+J+H+M+b(\mathcal B_*)+
    \max_i P_i+\max_{i\in\mathcal B_*} D_i+Ms_0\right)
$$ with empty maxima equal to zero. These are post-load bounds. Reading and parsing the archive adds $O(C_{\rm arc}+R_{\rm raw}+L+J+GW_-+H+T_Z)$ time and $O(C_{\rm arc}+R_{\rm raw}+L+J+H+S_Z)$ peak space in bytes/words up to constant machine-word factors, with $$
R_{\rm raw}=O(L+J+GW_-+G\log(1+J)+J\log(1+LG/J)).
$$ In particular $GW_-$ cannot be omitted when carriers are sparse. Search, pair kernels and sketches all incur the loader cost; output serialization is additional where not included. No rectangular sequence matrix or full carrier-membership expansion by position is used. Score optimality is not a claim of optimal wall-clock time or a lower bound against other algorithms.*

*Proof.* At any $p$, groups carrying different alternatives are disjoint because each record has one symbol. Assign the nonroot symbols from those groups and root to the complement. This recovers every element uniquely and yields the counts above directly. The masks cost exactly $8G\lceil(M-1)/8\rceil$ bits prior to optional coding; group counts cost $O(G\log(1+J))$ via LEB128. For a group of $j_g>0$ items ordered by increasing position, the nonnegative encoded gaps sum to at most $L$ (since each successive position increases at least one). Including per-gap overhead, varint length is $O(1+\log(1+x))$ for gap $x$. Concavity yields $O(j_g\log(1+L/j_g))$; applying weighted Jensen over groups gives $O(J\log(1+LG/J))$. The root's two-bit bytes plus gap-indexed exceptional bytes cost $O(L)$ bits by the same gap argument; allele streams and exceptional group item indices cost $O(J)$ as finite-alphabet symbols and sum of gaps at most $J$. The loader reads the file and inflates the seven streams into byte vectors. Packed mask words are assembled portably from up to eight bytes, padding bits are validated, and repeatedly clearing the lowest set bit enumerates exactly $H$ memberships after $GW_-$ word visits. The root unpack, allele decoding and gap scans take $O(L+J+R_{\rm raw})$ work by consuming gap-ordered exceptions alongside the ordered items. The compressed input, inflated streams, decoded root, item and membership vectors coexist during loading; the above additional peak-space bound follows by summing those objects and decoder scratch. No entropy model for real carrier sets, nor compression to the entropy of an average frequency, is assumed.

For a fixed column with root symbol $r$ and symmetric kernel $K(a,b)$ define $z=K(r,r)$, $u(a)=K(a,r)-z$, and $v(a)=K(a,a)-z$. Initialize every pair to $z$. A carrier group for alternate $a$ adds $u(a)$ if exactly one member belongs to it and $v(a)$ if both members belong. If two distinct groups at the column have alleles $a,b$ and the two members lie in the two different groups, additionally add $$
\delta(a,b)=K(a,b)-K(a,r)-K(r,b)+K(r,r).
$$ At each column each member is either root or belongs to exactly one alternative group. The four cases (both root, one alternate, both same alternate, both distinct alternate) give precisely $K$ by substitution; the formula includes diagonal pairs. Aggregate the single-group contributions over its items before visiting the carrier pairs. Enumerating all carrier-to-member pairs costs $O(M|C_g|)$ per group, including the time to initialize flags. A hash map storing co-position group--allele items takes $O(J)$ expected work and words; with at most four alternatives per column, each co-position group-pair enumeration has constant overhead. Define $$
U=\sum_p\sum_{g<h:\,g,h\text{ at }p}|C_g||C_h|.
$$ Cross-group correction products take $O(U)$ operations. Initialization costs $O(L+M^2)$ including the root kernel sum and any common-core mask. Apply this argument simultaneously to $K_c(a,b)=\mathbf1[a,b\text{ callable}]$ and $K_d(a,b)=K_c(a,b)\mathbf1[a,b\text{ incompatible}]$, where incompatibility is byte inequality except for the IUPAC mask rule. The sums are $c_{ij}$ and $d_{ij}$, respectively. All intermediate terms are signed and no per-site carrier expansion is stored. The common-core mask is built in $O(L+J)$ by marking uncallable root or alternate symbols (the root is one of the samples). Per-record callable lengths follow independently from root callable length plus the sum of each incident group's single-record callability delta. This proves the claimed complexities and handles a missing root allele restored in only some carriers.

For search, prepare five root position bitplanes, a variant-position mask, and five $W$-word sample masks per variable column, including the root complement. For each shifted pattern position, root filter regards every variable column as a wildcard, so a true match cannot be excluded. Across at most $\lceil(L-q+1)/64\rceil$ position words, maintain bitsets of offsets with exactly $h$ mismatches, $h=0,\ldots,d$. Initially only zero mismatches have live bits. For a mismatch mask $B$, update in descending $h$: $D_h'=(D_h\land\neg B)\lor(D_{h-1}\land B)$ with $D_{-1}=0$. Induction on the scanned pattern prefix proves exact mismatch counts. Repeat the recurrence on $W$ sample words at each surviving offset, this time using actual per-allele masks for variable columns and the selected pattern compatibility rule for invariant columns. At a variable column, bitwise OR the at most five allele masks whose symbols match; at the reference-filter stage use the corresponding OR of root position planes. An empty query produces no hits. Mask tail bits. This proves soundness and completeness for Hamming distance $\le d$. Preparation costs $O(L+J W+P+S\log(1+S))$ expected operations and $O(L+SW+J+H)$ words, and enumerating the output adds one operation per emitted hit (up to $MQ$).

For sketches, let $\eta_i(h)$ count valid windows hashing to $h$. Outside the affected starts the root and sample agree on every symbol; within the disjoint merged intervals the local overlay supplies exactly the reconstructed $k$ symbols. Thus $\eta_i(h)=\eta_0(h)+\Delta_i(h)$ for each retained hash, with signed removal and insertion of occurrences. The canonical-word sentinel lies outside the 62-bit word domain, so invalid windows and real hashes are never confused. Each lost root key requires at least one affected start holding that key; distinct lost keys require distinct such starts. At most $A_i=D_i$ root keys can therefore disappear. For each sparse record the truncated prefix has $s_0+\max_{j\in\mathcal B}D_j$ distinct keys, of which at least $s_0$ survive. Their hashes are at most $\zeta$, hence no key above $\zeta$ can occur among the smallest $s_0$ of a sparse sample, even after new hashes are inserted. If the prefix is not truncated, all root keys are stored and all new hashes are considered. For a retained key, every occurrence was counted: once the heap fills its maximum can only decrease, so a key discarded or evicted never becomes eligible later. Thus counts are exact on the considered domain. Merging and taking the first $s$ positive counts produces exactly the full-reconstruction sketch, including repeated windows, newly valid windows and deleted last occurrences.

*When is a shorter prefix sufficient?* Let $r_i$ be the rank in the root of the largest surviving root key in the final sketch, with $r_i=0$ if none survives. For deletion-only edits, a merge using a root prefix and deletion events alone is exact if and only if the prefix has at least $r_i$ keys. A shorter prefix omits a required survivor, and a longer one includes every required key with its exact updated count. The bound can be attained even with overlapping windows. With $k=5$ the ten windows of `CTGAAGCGCAAACA` have distinct hash ranks $3,2,1,10,4,7,8,9,6,5$ in start order. Replacing the first three symbols by N invalidates precisely the first three windows. For $s=4$, the new sketch has ranks $4,5,6,7$, requiring $s+D_i=7$ root keys. This is a witness for prefix reuse, not a storage lower bound for arbitrary indexes.

The prefix scan and sorting of retained keys cost $O(L\lambda(b(\mathcal B)))$ in expected hash-table operations and heap work, since $b(\mathcal B)\le L$. Building membership lists costs $O(H)$; gathering and sorting patches twice takes $O(P_i\log(1+P_i))$ per record; the sorted interval-union scan adds $O(P_i)$ work and $O(1)$ space besides the reusable patch vector. Each merged affected interval adds at most $k-1$ warm-up positions, hence for $k\le31$ local scanning is $O(A_i)$ with $A_i\le D_i$. The at most $2A_i$ signed events are sorted and coalesced in $O(D_i(1+\lambda(2D_i)))$ work. In the merge, every examined key is emitted or canceled by a negative delta, hence $O(s_0+A_i)$ work. For a virtual-streamed record the rolling overlay visits $L$ positions and a bounded heap takes $O(L(1+\lambda(s_0)))$ time; the final heap sort is absorbed because $s_0\le L$. Both branches have exact hash semantics. Root and carrier data occupy $O(L+J+H)$ space; the root prefix, one sample's patches and events, and output account for the remaining terms. Hash-table bounds are expected, not deterministic worst-case guarantees.

For any fixed subset size $t$, the first $t$ records sorted by $D_i$ minimize both the maximum $D_i$ and the sum of $w_i$, since $w_i$ is nondecreasing. These minimize the prefix and local terms simultaneously, while the streaming term is fixed. Evaluating all $t$, including zero, therefore minimizes $\Psi$. Sorting costs $O(M\log(1+M))$ and the cumulative scan costs $O(M)$. The preceding bounds give the stated running time after adding common sorting and output costs. ◻

<a id="sec:evaluation"></a>

## Experimental evaluation

### Substitution panels from two public cohorts

We systematically selected 128 samples per study in published column order (1001 Genomes Consortium 2016; Huang et al. 2014). We projected all organelle calls from [1001 Genomes v3.1](https://1001genomes.org/data/GMI-MPI/releases/v3.1/) onto the *Arabidopsis thaliana* TAIR10 plastid and mitochondrial references (154,478 and 366,924 bases). From the [dm6 Drosophila Genetic Reference Panel](https://doi.org/10.5281/zenodo.155396) we took three 154,478-base windows on 2L at offsets 1, 2 and 3 Mb. We retained 19,639 passing biallelic substitutions with matching reference bases and excluded 1,968 other records. We encode missing calls as N. Positions outside retained sites keep the reference, which can increase sharing. The lossless inputs are these projections. We exclude identifiers, quality and metadata.

##### Paired measurements.

We used one Core Ultra 9 275HX under Linux (WSL2) with GCC and a portable Release build. Suites shared this host. We reran indexed intervals and coordinate tests. The original panel, unindexed sketch and full-file timings predate local extension. Separate hosted runs repeated the plant assembly sketch and whole-assembly interval comparisons with the release code. For the panel comparison we timed 12 fresh processes per guest cache state in balanced order, including startup and output. We checked page residency after reading or evicting files. Each input was built four times with one worker. We compared GNC `--max --aligned`, BGZF with both indexes and two level-9 Zstandard controls storing the row width and concatenated rows, optionally XORed against the first. We verified all round trips.

##### Algorithms.

At $k=21$, $s=1000$, two controls sketch fully reconstructed rows by bounded heap or partial sorting. HTSlib 1.22.1 fetches one BGZF row at a time. Both batch controls reconstruct all rows. All paths share rolling hashes and serialization. All 1,440 timed sketch outputs matched an independent oracle. Ratios summarize within-trial pairs before taking medians.

<a id="tab:cohorts"></a>

**Table 2.** Mean fraction of changed 21-base windows relative to the first row, archive sizes for GNC (G) and XOR (X), and median warm sketch times in ms. Heap and Partition include GNC decoding.

| Panel   | Changed (%) |  G kB |  X kB | Direct |  Heap | Partition |  BGZF |  Zstd |   XOR |
|:--------|------------:|------:|------:|-------:|------:|----------:|------:|------:|------:|
| Plastid |        1.08 |  42.6 |  63.6 |   23.9 | 223.2 |     257.3 | 229.1 | 232.8 | 228.5 |
| Mito.   |        0.72 |  96.8 | 137.0 |   25.5 | 336.5 |     581.0 | 496.9 | 405.0 | 483.7 |
| Fly 1   |       15.74 | 125.4 | 285.4 |  146.1 | 165.1 |     199.7 | 185.9 | 174.7 | 170.4 |
| Fly 2   |       12.66 | 102.1 | 224.0 |  117.5 | 162.4 |     204.8 | 181.2 | 164.1 | 176.1 |
| Fly 3   |       13.59 | 112.8 | 249.9 |  122.0 | 159.6 |     157.0 | 167.2 | 163.6 | 168.8 |

All plant rows shared a prefix. Fly panels combined reuse with virtual scans. Median paired warm heap/direct ratios were 9.23 and 13.89 for plants and 1.11--1.45 for flies. Swapping the first and 65th rows preserved every sketch after undoing the permutation. The smallest warm ratio across both orders was 1.11. Cold BGZF/direct ratios ranged from 1.14 to 16.89.

Among these four representations, GNC used the fewest bytes, followed by XOR. On the original orders, direct peak RSS was 7.5--11.7 MiB versus 7.0--7.7 for BGZF and 26.0--52.3 for GNC reconstruction with a heap. BGZF won every warm interval comparison by median latency (2.07--3.04 ms versus 3.75--13.81 ms).

##### Limits of direct execution.

Across six synthetic panels per density ($L=120{,}000$), median warm reconstruction/direct ratios were 6.01 for sparse edits (32 rows, 0.02%), 4.76 with one dense row and 0.82 for dense edits (16 rows, 5%). On [sacCer3](https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/), a 1,024-base request in an entropy-coded archive required reconstruction and took 622 ms warm versus 2.10 ms with BGZF.

### Selecting records without decoding the panel

We selected the 64 odd-indexed rows in descending order from each original panel. Direct selection and the earlier row-based encoder produced byte-identical archives in six alternating trials each. Decoding confirmed the selected order. Direct medians were 6.5--21.1 ms. The earlier encoder took 1.79--6.96 times as long. Median peak memory fell by 39--71%.

### Structural sketches without stored hashes

We reused [Col-0](https://zenodo.org/records/21628285), [scurvygrass](https://zenodo.org/records/22108524), [yeast assemblies](https://zenodo.org/records/19046865), [ScRAP mitochondria](https://zenodo.org/records/13855346), [four worm assemblies](https://zenodo.org/records/1163382) and [37 ungapped spurge plastomes](https://zenodo.org/records/11056291). Two reader versions and a reconstruction control used identical unindexed archives, hashing code and up to eight workers. We ran all six orders with warm files.

<a id="tab:reader"></a>

**Table 3.** Median elapsed time and peak RSS for all rows at $k=21$, $s=1000$.

| Collection  |  Mb | Full ms | Prior ms | Direct ms | Full MiB | Prior MiB | Direct MiB |
|:------------|----:|--------:|---------:|----------:|---------:|----------:|-----------:|
| Col-0       | 376 |     924 |      422 |       422 |      713 |        90 |         90 |
| Scurvygrass | 618 |    1686 |     1233 |      1215 |     1102 |       326 |        326 |
| Yeast       | 343 |     869 |      374 |       369 |      793 |       158 |        158 |
| ScRAP       |  19 |      68 |       78 |        92 |       45 |        21 |         21 |
| Worm        | 418 |    2064 |     1242 |      1227 |      652 |       106 |        107 |
| Spurge      |   6 |      43 |       17 |        23 |       21 |         7 |          7 |

All 108 runs agreed on ordered hashes within each collection (Table [3](#tab:reader)). Direct scans were faster than reconstruction in 30 of 36 pairs. ScRAP favored reconstruction (68 versus 92 ms). On scurvygrass, direct peak RSS was 326 MiB versus 1,102 for reconstruction. Additional pairs matched at $(k,s)=(17,1501)$ and $(45,127)$. At $k=45$ sequential packed scans lost all six single comparisons. Lengths, composition and N intervals matched independent FASTA scans.

##### Hosted replication.

A Linux guest with two logical CPUs on an Intel Xeon 6975P-C ran six alternating trials per reader on the same Col-0 and scurvygrass input bytes at $k=21$, $s=1000$. Both readers shared each archive and matched the reference hashes. On Col-0 direct sketching took 2.24 s and 91 MiB peak RSS versus 1.62 s and 707 MiB for reconstruction. On scurvygrass it took 4.61 s and 326 MiB versus 3.06 s and 1,097 MiB. The memory savings held on both collections. The local timing advantage did not carry over. The earlier parser produced different archives, and the runner offered fewer CPUs, so this comparison cannot isolate a hardware effect.

### Native interval access

On six earlier inputs we drew records uniformly with replacement, then valid starts uniformly within records. These include [toad mitochondria](https://zenodo.org/records/14044209) and the first 5 Mb of each assembly in two UCSC pairs (droYak2/droEre1 and cb3/caeRem3). Six balanced orders per guest cache state included startup and output. GNC read a region file with one worker. AGC 3.2.5 received command-line intervals with 12 workers. We checked guest residency before each trial. Host and device caches were uncontrolled.

<a id="tab:ranges"></a>

**Table 4.** Archive sizes and cold median batch times (ms) for 32 intervals of up to 50 bases or 1,000 of up to 500. Prior uses the preceding parser and index. AGC uses default compression and the faster of two prefetch medians. Warm 1k gives GNC time.

| Collection    |  AGC MB |  GNC MB | Prior 32 | AGC 32 | GNC 32 |  AGC 1k | GNC 1k | Warm 1k |
|:--------------|--------:|--------:|---------:|-------:|-------:|--------:|-------:|--------:|
| Toad          |  0.0361 |  0.0403 |     1.34 |   2.31 |   1.42 |    9.06 |   2.78 |    2.46 |
| Fly pair      |  1.8402 |  2.7197 |     3.67 |   8.02 |   3.62 |   95.14 |   6.70 |    4.94 |
| Nematode pair |  2.4545 |  2.4333 |     3.00 |  47.23 |   2.99 |  723.32 |   4.14 |    2.56 |
| Col-0         | 35.8187 | 55.3714 |     8.67 |  10.79 |   9.84 |   46.04 |  30.41 |    4.12 |
| Yeast         | 49.5990 | 44.2654 |    12.03 | 166.87 |  12.46 | 3992.87 |  25.98 |    4.34 |
| Worm          | 28.1428 | 35.4361 |    12.88 |  18.51 |  12.33 |   58.70 |  20.77 |    4.46 |

All 864 batches and 108 indexed sketches matched their references. All archives restored the standardized FASTA. Indexed GNC had lower medians than both AGC settings in 24 of 24 comparisons and the preceding GNC in 12 (Table [4](#tab:ranges)). Samtools won the short cold worm batch. Combined size rose from 137.2 to 140.3 MB (2.2%). AGC used 117.9 MB and was smaller on four inputs.

##### Whole assemblies and equal worker counts.

We kept all 14,748 records (309 Mb) from UCSC [droSim1](https://hgdownload.soe.ucsc.edu/goldenPath/droSim1/bigZips/) and [droSec1](https://hgdownload.soe.ucsc.edu/goldenPath/droSec1/bigZips/) in order, uppercased bases and assigned positional names. With one worker per tool, GNC and AGC used 59.39 and 61.96 MB. For 1,000 requests GNC took 13.6 ms warm and 45.0 ms cold, against 700.4 and 732.2 ms for AGC. The preceding GNC took 13.4 and 43.3 ms. Plain indexed FASTA won the short cold batch. A clean same-host repeat gave 38.0 and 120.4 ms for GNC under shared load. All 288 batches matched.

A separate AMD EPYC 9V45 Linux guest repeated the same one-worker experiment. The interval requests, archive sizes and reconstruction checks matched the local run. GNC had lower medians than the faster AGC configuration in all four batch and cache combinations. The hosted medians for 32 requests were 9.3 versus 29.0 ms warm and 31.6 versus 41.3 ms cold. For 1,000 requests they were 18.3 versus 780.9 ms warm and 127.0 versus 811.5 ms cold. These times include process startup and output.

### Coordinate accuracy versus symbol accuracy

Six unequal records derived from a 120,000-base root include 0.5% substitutions, 2,000-base deletions, 1,000-base insertions and a 10,000-base inversion. The generator tracks coordinates independently of the parse. GNC recovered 109,970 of 110,000 common coordinates and added three (99.973% recall, 99.997% precision). All 15 pair gates agreed, with mean and maximum absolute conditional-identity errors of 0.001114 and 0.003317 percentage points. Neither method defined a pair in the short-fragment or unrelated controls.

##### Labelled coordinate and strand challenge.

We compared three parses on eight labelled five-record panels (Table [5](#tab:mapping_truth)). Precision divides correct coordinate-and-strand assignments by reported anchors, recall by planted anchors. Every predicted symbol matched reconstruction. At 1, 5, 12 and 25% substitutions indexed packing recovered 35,993, 35,901, 34,403 and 36,000 of 36,000 anchors per row. Plain packing recovered 21,519 in the last row.

<a id="tab:mapping_truth"></a>

**Table 5.** Coordinate and strand precision (P) and recall (R) in percent. Max forces `c --max --no-panel`. Pack and Index preserve the complete FASTA input.

| Scenario               |   Max P |   Max R |  Pack P |  Pack R | Index P | Index R |
|:-----------------------|--------:|--------:|--------:|--------:|--------:|--------:|
| Indels and inversions  |  99.994 |  99.994 |  99.994 |  99.994 |  99.994 |  99.994 |
| Segmental duplications |  96.958 |  96.958 |  95.945 |  95.945 |  99.997 |  99.997 |
| Near paralogs          |  98.014 |  98.014 |  99.996 |  99.996 |  99.996 |  99.996 |
| Tandem mobile repeat   |  98.690 |  98.678 |  99.993 |  99.980 |  99.993 |  99.980 |
| Fragmented assemblies  | 100.000 | 100.000 | 100.000 | 100.000 | 100.000 | 100.000 |
| Competing blocks       |  95.944 |  95.944 |  95.944 |  95.944 |  99.998 |  99.998 |
| Divergence ladder      | 100.000 |  78.494 | 100.000 |  83.021 | 100.000 |  98.817 |
| Complex rearrangements | 100.000 |  99.997 | 100.000 |  99.997 | 100.000 |  99.997 |

##### Gaps and cost.

On 12 development roots, variable-gap recall rose from 85.50 to 99.01% with six errors reduced to zero. All 816,601 ungapped labels at 25% substitution remained correct. Across six execution orders per root, median size was 465 kB previously, 475 kB with only the parser changed and 241 kB with the full revision. The latter two exported identical coordinates. Median encoding fell from 28.0 to 23.3 ms and coverage with export from 39.3 to 21.3 ms.

After a further 24 pilot roots we froze the implementation. We generated 32 independent roots (30--60 kb, expected GC fraction 0.30--0.70), varied strand and trimming, and replaced 0--600 bases with 0--600 random bases per gap. At 25% substitution, recall for one, three and eight gaps rose from 77.8, 64.0 and 29.9% to 99.1, 96.4 and 87.4%, with no false assignments. The eight-gap gain was 57.5 percentage points (95% paired bootstrap interval 48.7--66.5 across 10,000 root resamples). The worst eight-gap row recovered 59.7%. All seven related rows per root gained correct links. Three short replacements (1--32 bases each side) gave 52 errors in 1,414,468 predictions. Neither build linked unrelated rows. Across six orders, median size fell from 255 to 186 kB and export time from 18.8 to 17.1 ms, but encoding rose from 17.1 to 19.4 ms and peak export memory from 11.5 to 13.8 MiB.

##### Public alignments.

For each of three unseen UCSC net alignments we took ten consecutive windows of 100,000 columns, removed gaps and scored predictions against shared canonical columns. Recall changed from 49.58 to 49.25% on [sheep--cattle](https://hgdownload.soe.ucsc.edu/goldenPath/oviAri3/vsBosTau8/), 90.70 to 90.77% on [macaque--baboon](https://hgdownload.soe.ucsc.edu/goldenPath/rheMac10/vsPapAnu2/) and 1.79 to 2.02% on [rabbit--guinea pig](https://hgdownload.soe.ucsc.edu/goldenPath/oryCun2/vsCavPor3/). Final precision was 93.97, 97.37 and 98.30%, respectively. Windows share assemblies. The hosted run reproduced the coordinate counts and paired intervals. Agreement with published columns cannot establish ancestry.

### Sensitivity to tuning

Before seed recovery, doubling the minimum indexed copy score from 64 to 128 saved 4.2% across the six inputs but reduced divergence-series recall from 62.1 to 54.0%. On three additional windows of the same fly study, planner weights 2, 4 and 8 selected prefix, hybrid and virtual scans. All 54 sketches agreed within windows. Weight 4 had the lowest median times and weight 8 the lowest memory.

### Storage and recovery

With the earlier parser on three standardized collections (toad, Col-0 and yeast), all 54 codec trials restored the input bytes. MBGC mode 1 produced the smallest archives in this comparison. Table [6](#tab:codec) shows the larger two inputs. NAF level 1 encoded fastest with low memory use. GNC `pack` retains packed literals for queries. Without an index, one central interval per record took 888 ms on Col-0 versus 6 ms with samtools on indexed FASTA. Separately, `cf --max` reduced the Col-0 and yeast archives to 30.45 and 41.28 MB but can require reconstruction for sequence access.

<a id="tab:codec"></a>

**Table 6.** Median cost of three full-file round trips per codec under shared load. Sizes include framing and references. GNC used plain `pack` without an interval index. Memory is process peak RSS.

| Input | Codec    |     MB | Encode s | Decode s | Enc. MiB | Dec. MiB |
|:------|:---------|-------:|---------:|---------:|---------:|---------:|
| Col-0 | GNC pack |  38.60 |    21.31 |     1.25 |      916 |      713 |
|       | AGC      |  35.82 |    18.42 |     1.02 |     1049 |      223 |
|       | MBGC 1   |  34.92 |    26.39 |     6.51 |     2155 |      728 |
|       | NAF 1    |  86.43 |     0.87 |     0.34 |        7 |        5 |
|       | gzip 6   | 101.77 |    66.31 |     1.24 |        2 |        2 |
| Yeast | GNC pack |  71.26 |    33.69 |     1.04 |     1058 |      793 |
|       | AGC      |  49.60 |   217.53 |    10.17 |      655 |      162 |
|       | MBGC 1   |  40.48 |    20.86 |     5.33 |      982 |      602 |
|       | NAF 1    |  83.60 |     0.63 |     0.29 |        7 |        5 |
|       | gzip 6   |  98.01 |    54.91 |     0.98 |        2 |        2 |

Across both orders of the five projected panels, `cf --max` saved 4.3--15.0% against the smallest tested specialist archive. On four further standardized studies it won on fish and vipers, MBGC on iguanas and NAF on grasses. Preserving the original symbols and layout changed the viper winner to NAF. Trying both penalties took 1.72--3.26 times as long as fixing penalty 3 on these four standardized inputs, with identical output. GNC restored all eight original files, 33 original assembly files and 20 earlier inputs byte for byte.

## Scope and open problems

Shared work helps most on sparse panels. A structural scan can visit every base. Repeated processes measure within-host variability. The hosted runs repeat existing workloads on different hardware. The UCSC prefixes sample only part of each assembly, and the whole fly pair appeared in the pilot. Further independent collections would test generalization. Root swaps share inputs and reference filling can increase redundancy. These experiments establish neither a universal compression ranking nor an optimal planner weight.

For structural archives the critical limit is the set of comparable positions. Repeats and fragmentation can preserve every emitted symbol while changing the inferred coordinate. Report callable length alongside distance and establish alignment and sampling assumptions independently.

## Availability and reproducibility

The MIT-licensed package at <https://github.com/querielo/gnc> provides C++20 sources, bindings, tests, independent oracles, commands, hashes, raw trials and table generators. Version `1.0.0` and the hosted benchmark supplement are archived at [doi:10.5281/zenodo.25428702](https://doi.org/10.5281/zenodo.25428702). The query supplement defines secondary estimators. The benchmark supplement provides settings, quartiles, setup costs, peak memory and replication scripts. The [hosted results](https://github.com/querielo/gnc/tree/main/benchmarks/hosted) include raw timings and runner metadata.

## Funding

This work received no funding.

## Competing interests

The author declares no competing interests.

## Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

During the preparation of this work, the author used ChatGPT (OpenAI) for copyediting, grammatical correction, and language polishing of the manuscript, and to assist with software implementation. The author reviewed and edited the resulting text as needed and takes full responsibility for the content of the article.

## References

1001 Genomes Consortium. 2016. "1,135 Genomes Reveal the Global Pattern of Polymorphism in Arabidopsis thaliana." *Cell* 166 (2): 481--91. <https://doi.org/10.1016/j.cell.2016.05.063>.

Benjamini, Yoav, and Yosef Hochberg. 1995. "Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing." *Journal of the Royal Statistical Society: Series B* 57 (1): 289--300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.

Collet, Yann, and Murray Kucherawy. 2021. *Zstandard Compression and the Application/Zstd Media Type*. RFC No. 8878. Internet Engineering Task Force. <https://doi.org/10.17487/RFC8878>.

Danek, Agnieszka, and Sebastian Deorowicz. 2018. "GTC: How to Maintain Huge Genotype Collections in a Compressed Form." *Bioinformatics* 34 (11): 1834--40. <https://doi.org/10.1093/bioinformatics/bty023>.

Deorowicz, Sebastian, Agnieszka Danek, and Heng Li. 2023. "AGC: Compact Representation of Assembled Genomes with Fast Queries and Updates." *Bioinformatics* 39 (3): btad097. <https://doi.org/10.1093/bioinformatics/btad097>.

Deorowicz, Sebastian, Agnieszka Danek, and Marcin Niemiec. 2015. "GDC 2: Compression of Large Collections of Genomes." *Scientific Reports* 5: 11565. <https://doi.org/10.1038/srep11565>.

Durbin, Richard. 2014. "Efficient Haplotype Matching and Storage Using the Positional Burrows--Wheeler Transform (PBWT)." *Bioinformatics* 30 (9): 1266--72. <https://doi.org/10.1093/bioinformatics/btu014>.

Ebler, Jana, Peter Ebert, Wayne E. Clarke, et al. 2022. "Pangenome-Based Genome Inference Allows Efficient and Accurate Genotyping across a Wide Spectrum of Variant Classes." *Nature Genetics* 54: 518--25. <https://doi.org/10.1038/s41588-022-01043-w>.

Grabowski, Szymon, and Tomasz M. Kowalski. 2022. "MBGC: Multiple Bacteria Genome Compressor." *GigaScience* 11: giab099. <https://doi.org/10.1093/gigascience/giab099>.

Grabowski, Szymon, Tomasz M. Kowalski, and Robert Susik. 2026. "FFC: A Scalable FASTA Compressor." *Bioinformatics* 42 (3): btag132. <https://doi.org/10.1093/bioinformatics/btag132>.

Holley, Guillaume, and Páll Melsted. 2020. "Bifrost: Highly Parallel Construction and Indexing of Colored and Compacted de Bruijn Graphs." *Genome Biology* 21: 249. <https://doi.org/10.1186/s13059-020-02135-8>.

Huang, Wen et al. 2014. "Natural Variation in Genome Architecture among 205 Drosophila melanogaster Genetic Reference Panel Lines." *Genome Research* 24 (7): 1193--208. <https://doi.org/10.1101/gr.171546.113>.

Hudson, Richard R., Montgomery Slatkin, and Wayne P. Maddison. 1992. "Estimation of Levels of Gene Flow from DNA Sequence Data." *Genetics* 132 (2): 583--89. <https://doi.org/10.1093/genetics/132.2.583>.

Jain, Chirag, Luis M. Rodriguez-R, Adam M. Phillippy, Konstantinos T. Konstantinidis, and Srinivas Aluru. 2018. "High Throughput ANI Analysis of 90K Prokaryotic Genomes Reveals Clear Species Boundaries." *Nature Communications* 9: 5114. <https://doi.org/10.1038/s41467-018-07641-9>.

Kryukov, Kirill, Mahoko Takahashi Ueda, So Nakagawa, and Tadashi Imanishi. 2019. "Nucleotide Archival Format (NAF) Enables Efficient Lossless Reference-Free Compression of DNA Sequences." *Bioinformatics* 35 (19): 3826--28. <https://doi.org/10.1093/bioinformatics/btz144>.

Kuruppu, Shanika, Simon J. Puglisi, and Justin Zobel. 2010. "Relative Lempel--Ziv Compression of Genomes for Large-Scale Storage and Retrieval." *String Processing and Information Retrieval*, LNCS, vol. 6393: 201--6. <https://doi.org/10.1007/978-3-642-16321-0_20>.

Layer, Ryan M., Neil Kindlon, Konrad J. Karczewski, Exome Aggregation Consortium, and Aaron R. Quinlan. 2016. "Efficient Genotype Compression and Analysis of Large Genetic-Variation Data Sets." *Nature Methods* 13: 63--65. <https://doi.org/10.1038/nmeth.3654>.

Li, Liubin et al. 2023. "GBC: A Parallel Toolkit Based on Highly Addressable Byte-Encoding Blocks for Extremely Large-Scale Genotypes of Species." *Genome Biology* 24: 76. <https://doi.org/10.1186/s13059-023-02908-x>.

Liao, Wen-Wei, Mobin Asri, Jana Ebler, Daniel Doerr, Marina Haukness, et al. 2023. "A Draft Human Pangenome Reference." *Nature* 617 (7960): 312--24. <https://doi.org/10.1038/s41586-023-05896-x>.

Navarro, Gonzalo. 2021. "Indexing Highly Repetitive String Collections, Part I: Repetitiveness Measures and Part II: Compressed Indexes." *ACM Computing Surveys* 54 (2): 1--64. <https://doi.org/10.1145/3434399>.

Nurk, Sergey, Sergey Koren, Arang Rhie, Mikko Rautiainen, Andrey V. Bzikadze, et al. 2022. "The Complete Sequence of a Human Genome." *Science* 376 (6588): 44--53. <https://doi.org/10.1126/science.abj6987>.

Ondov, Brian D., Todd J. Treangen, Páll Melsted, et al. 2016. "Mash: Fast Genome and Metagenome Distance Estimation Using MinHash." *Genome Biology* 17: 132. <https://doi.org/10.1186/s13059-016-0997-x>.

Saitou, Naruya, and Masatoshi Nei. 1987. "The Neighbor-Joining Method: A New Method for Reconstructing Phylogenetic Trees." *Molecular Biology and Evolution* 4 (4): 406--25. <https://doi.org/10.1093/oxfordjournals.molbev.a040454>.

Sousa, Maria J. P., Armando J. Pinho, and Diogo Pratas. 2024. "JARVIS3: An Efficient Encoder for Genomic Data." *Bioinformatics* 40 (12): btae725. <https://doi.org/10.1093/bioinformatics/btae725>.

Tajima, Fumio. 1989. "Statistical Method for Testing the Neutral Mutation Hypothesis by DNA Polymorphism." *Genetics* 123 (3): 585--95. <https://doi.org/10.1093/genetics/123.3.585>.

Watterson, G. A. 1975. "On the Number of Segregating Sites in Genetical Models without Recombination." *Theoretical Population Biology* 7 (2): 256--76. <https://doi.org/10.1016/0040-5809(75)90020-9>.

Ziv, Jacob, and Abraham Lempel. 1977. "A Universal Algorithm for Sequential Data Compression." *IEEE Transactions on Information Theory* 23 (3): 337--43. <https://doi.org/10.1109/TIT.1977.1055714>.

[^1]: Correspondence: `d503@acmer.me`. ORCID: [0009-0001-9537-0818](https://orcid.org/0009-0001-9537-0818).
