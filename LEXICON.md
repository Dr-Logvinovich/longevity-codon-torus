# LEXICON.md — Unified Formal Glossary, Klein $`V_4`$ Spectral Algebra & Bioinformatics Translation Guide

> **Scope:** Complete 1-to-1 mathematical and bioinformatics specification for the entire four-repository **Double-Stranded Codon Torus** research ecosystem (**Parts I–VI**): `codon-torus-syntax`, `human-t2t-torus-atlas`, `virome-oncogenomics-torus`, and `longevity-codon-torus`.
>
> **Context & Peer-Review Trigger:** Written directly in response to constructive questions raised by **Kevin McKernan**, **Dr. Jack Kruse**, and **Christophe Chauprade** (November 2026) requesting:
> 1. Exact, unambiguous definitions for every non-standard term (mapping each geometric/biophysical concept to standard molecular biology and information theory);
> 2. A clear mechanistic explanation of how toric genomic patterns could relate to longevity and biophysical sequence stability (strictly separating measured facts from hypotheses);
> 3. Strict statistical, evolutionary, and biological controls proving functional relevance beyond GC composition, effective population size ($`N_e`$), body mass, or shared phylogeny.
>
> **Authors:** Victor Logvinovich & Jean-Claude Perez

---

## Core Design Principle (The Zero-Ambiguity Rule)

No custom term anywhere in this four-repository ecosystem is valid unless it maps 1-to-1 to:
1. **An exact closed-form mathematical definition** implemented directly in our open-source Python engines (zero hidden parameters, zero black boxes);
2. **A standard molecular biology, bioinformatics, or information-theory counterpart**;
3. **An explicit epistemic label** separating pure mathematical identities (`EXACT_MATH`), out-of-sample measurements on public NCBI/COSMIC databases (`EMPIRICAL_TEST` / `NULL_RESULT`), and testable biological hypotheses (`OPEN_CONJECTURE`).

### Unified Four-Repository Architecture (Parts I–VI)

| Part | Repository | Scope & Public Datasets Audited | Core Mathematical Layer |
| :--- | :--- | :--- | :--- |
| **Parts I–III** | [`codon-torus-syntax`](https://github.com/Dr-Logvinovich/codon-torus-syntax) | 54–100 NCBI RefSeq genomes (~521k genes, 5 observed genetic codes across 8 verified NCBI tables); TP53/RAS intron–exon splicing; Max-CAI recoding | Codon Torus $`T_4^3`$, 10-Model / 8-Level Null Stack ($`H_0`$–$`H_7`$, incl. $`H_{2b}, H_{3b}`$), Zero-RNG Analytical Tower, $`16 \times 16`$ Dinucleotide Screen, Klein $`V_4`$ |
| **Part IV** | [`human-t2t-torus-atlas`](https://github.com/Dr-Logvinovich/human-t2t-torus-atlas) | Complete Human T2T-CHM13v2.0 genome (all 24 chromosomes, 3.12 Gb / 3,117,275,501 bp; 2.813 Gb non-satellite euchromatin) | Whole-chromosome Klein $`V_4`$ PR2 decomposition, Kittler–Illingworth satellite partitioning, multi-lag triplet syntax ($`d = 6, 171`$ bp) |
| **Part V** | [`virome-oncogenomics-torus`](https://github.com/Dr-Logvinovich/virome-oncogenomics-torus) | 33 NCBI RefSeq viruses; 28 human cancer loci on T2T-CHM13v2.0 (COSMIC SBS); synthetic mRNA constructs | Viral mimicry, APOBEC3 vs. ZAP/CpG immune evasion axes, chiral mutagenesis on $`T_4^3`$ |
| **Part VI** | [`longevity-codon-torus`](https://github.com/Dr-Logvinovich/longevity-codon-torus) | 30 animal genomes (17 vertebrates + 13 invertebrates, incl. Aldabra giant tortoise & *C. elegans*); Zero-RNG v1.5.0 (64/64 self-tests) | Archelosaurian (Archosaur + Testudine) stasis, Beyond-$`M_2`$ cosine geometry, multi-lag memory decay, 5 evolutionary longevity strategies |

---

## 1. Master 1-to-1 Bioinformatics Translation Table

For molecular biologists and computational genomicists auditing any of the four repositories, every custom term maps directly to a standard concept:

| Ecosystem Term | Standard Bioinformatics / Statistics Equivalent | Repository / Function Reference | Epistemic Status |
| :--- | :--- | :--- | :--- |
| **Double-Stranded Codon Torus** ($`T_4^3`$) | Discrete 64-element codon state space $`(\mathbb{Z}/4\mathbb{Z})^3`$ equipped with the Watson–Crick reverse-complement involution $`\rho`$ | All 4 repos (`CODONS`, `_RC_PARTNER`) | `EXACT_MATH` |
| **Duplex Mirror Fibration** | Exact 2-to-1 quotient map collapsing the 64 codons into 32 unordered Watson–Crick reverse-complement pairs $`\lbrace c, \rho(c) \rbrace`$ | `codon-torus-syntax` (`MIRROR_PAIR_ID`, `N_MIRROR_PAIRS = 32`) | `EXACT_MATH` |
| **Geometric Form** | Static, order-independent strand-symmetry and compositional invariants (Chargaff 2nd parity / PR2 balance, GC, GC3, codon entropy) | `codon-torus-syntax` (`compute_geometric_form_metrics()`) | `EMPIRICAL_TEST` |
| **Informational Program** | Directed, reading-frame-specific sequential syntax ($`5' \to 3'`$ transition irreversibility and conditional codon-pair likelihood gain) | `codon-torus-syntax` (`flow_asymmetry_frob`, `d2b`, `d3b`, `dH5`–`dH7`) | `EMPIRICAL_TEST` |
| **Klein Four-Group** ($`V_4`$) **Spectral Algebra** | Exact orthogonal decomposition of any $`64 \times 64`$ transition matrix under $`V_4 = \lbrace I, R, C, \rho \rbrace`$ (codon-order transpose $`R`$, antiparallel duplex RC $`\rho`$, and codon-wise RC conjugation $`C = R \circ \rho`$) | All 4 repos (Parts III–VI) | `EXACT_MATH` |
| **Mirror** $`L_1`$ **Asymmetry** | Total variation distance ($`\frac{1}{2} L_1`$) from Chargaff's Second Parity Rule (PR2) across all 32 reverse-complement codon pairs | `codon-torus-syntax` (`mirror_l1_asymmetry`) | `EMPIRICAL_TEST` |
| **Markov Flow Asymmetry / Chiral Irreversibility** | Normalized Frobenius distance between the $`64 \times 64`$ codon-bigram matrix $`B`$ and its transpose $`B^T`$ (non-zero $`5' \to 3'`$ codon-transition arrow) | `codon-torus-syntax` (`flow_asymmetry_frob`) | `EMPIRICAL_TEST` |
| **Super-Codon Conditional Syntax** | 1st-order codon-pair Markov dependence $`P(c_{t+1} \mid c_t)`$ surviving after conditioning on codon bias, amino-acid dipeptides, and local DNA trimers | `codon-torus-syntax` (`deltas()`, `d0`..`d3b`) | `EMPIRICAL_TEST` |
| **Zero-RNG Analytical Null Tower** ($`H_0`$–$`H_{3b}`$; $`M_0, M_1, M_2`$) | Strictly deterministic hierarchy of closed-form Markov baselines (marginal, boundary-base, AA-dipeptide, dinucleotide, trigram, and $`16 \times 16`$ screen nulls) with zero PRNG calls | `codon-torus-syntax`, `longevity-codon-torus` | `EMPIRICAL_TEST` |
| **Two-Sided** $`16 \times 16`$ **Dinucleotide Screen** | Exact conditioning on the 4-base inter-codon interface $`(n_2(i), n_3(i), n_1(j), n_2(j))`$ (256 boundary states), isolating isochore-free cross-codon memory | `codon-torus-syntax` (Part III), `human-t2t-torus-atlas` | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Beyond-**$`M_2`$ **Residual &** `cos_Beyond-M2` | Higher-order codon-pair transition residual remaining after subtracting order-2 nucleotide/trigram background ($`M_2`$), compared across species by alignment-free cosine similarity | `longevity-codon-torus` (Part VI) | `EMPIRICAL_TEST` |
| **Multi-Lag Codon Memory Spectrum** ($`d = 1, 2, \dots, k`$) | Mutual information / transition irreversibility between codons or triplets separated by lag $`d`$, capturing periodic protein repeats (e.g., 28-codon $`\mathrm{C}_2\mathrm{H}_2`$ zinc fingers) and non-satellite chromosomal repeats (e.g., $`d = 171`$ bp internal Alu `CTCTACT`-to-poly(A) spacing) | Parts III, IV, VI | `EMPIRICAL_TEST` |
| **Kittler–Illingworth Partitioning** | Classical minimum-error unsupervised histogram thresholding separating euchromatic windows (2.813 Gb) from tandem centromeric satellite arrays on T2T-CHM13v2.0 | `human-t2t-torus-atlas` (Part IV) | `EMPIRICAL_TEST` |
| **APOBEC3 vs. ZAP/CpG Immune Evasion** | Orthogonal viral evasion directions on $`T_4^3`$: CpG dinucleotide depletion (evading host ZAP) vs. $`\mathrm{TCW}`$ motif depletion/asymmetry (evading host APOBEC3 cytidine deaminases) | `virome-oncogenomics-torus` (Part V) | `EMPIRICAL_TEST` |
| **Chiral Mutagenesis (COSMIC)** | Directional asymmetry of single-base substitution (SBS) mutations projected onto the $`V_4`$ odd/chiral subspaces across human cancer driver loci | `virome-oncogenomics-torus` (Part V) | `EMPIRICAL_TEST` |
| **Archelosaurian (Archosaur + Testudine) Stasis** | Empirically observed tight conservation of Beyond-$`M_2`$ codon-torus transition geometry across Archosauria and its sister clade Testudines (including the Aldabra giant tortoise) | `longevity-codon-torus` (Part VI) | `EMPIRICAL_TEST` |
| **Genomic "OS" Kernel** | Species-specific $`64 \times 64`$ conditional codon-pair transition matrix $`P_{\mathrm{species}}(c_{t+1} \mid c_t)`$ trained on curated RefSeq CDSs | `codon-torus-syntax` (`rcp(train["bigram"])`, `os_models[sp]`) | `EMPIRICAL_TEST` |
| **Splice-Junction Phase Reconstruction** | Log-likelihood gain of the spliced $`\mathrm{Exon}_k \to \mathrm{Exon}_{k+1}`$ codon transition vs. the unspliced $`\mathrm{Exon}_k \to \mathrm{Intron}_k`$ boundary across intron phases 0, 1, 2 | `codon-torus-syntax` (`analyze_splice_junctions()`) | `EMPIRICAL_TEST` |
| **Markov Mutability Rank** ($`1 \dots N_{\mathrm{sense}}`$) | Local two-transition codon log-likelihood rank of a wild-type codon among all $`N_{\mathrm{sense}}`$ sense codons (61 in standard code: Rank 1 = locally optimal; Rank 61 = maximally disfavored) | `codon-torus-syntax` (`markov_mutability_rank_61`) | `EMPIRICAL_TEST` |
| **Biotech Max-CAI Crash** | Collapse of conditional codon-pair syntax ($`\Delta_{2b}`$) and codon entropy ($`H_{64}`$) when replacing every amino acid by its single highest-frequency host codon ($`\mathrm{CAI} = 1.0`$) | `codon-torus-syntax` (`build_max_cai_sequence()`) | `EMPIRICAL_TEST` |
| **Viral "Genetic Trojan"** | Viral coding gene achieving positive conditional codon-pair compatibility ($`\Delta_{2b}, \Delta_{3b} > 0`$) under its host's $`64 \times 64`$ Markov kernel | `codon-torus-syntax` (`super_codon_proof_v14_8.py`, Module A: `VIRAL_TROJAN_PANEL`) | `EMPIRICAL_TEST` |
| **HGT "Torrent Network" Outlier** | Host-genome gene scoring substantially higher on both $`\Delta_{2b}`$ and $`\Delta_{3b}`$ under a non-vertebrate Markov kernel than under its native host kernel | `codon-torus-syntax` (`super_codon_proof_v14_8.py`, Module B: `foreign_engine_outliers`) | `EMPIRICAL_TEST` |

---

## 2. Exact Mathematical Foundations

### 2.1. Discrete Alphabet, Codon Torus & Exact Genetic Codes

- **Nucleotide alphabet:** $`\mathcal{B} = \lbrace \mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T} \rbrace`$ indexed by $`\lbrace 0, 1, 2, 3 \rbrace`$.
- **Codon state space:** $`\mathcal{C} = \mathcal{B}^3 \cong (\mathbb{Z}/4\mathbb{Z})^3 = T_4^3`$, with cardinality $`N_C = 64`$. Each codon $`c \in \lbrace 0, \dots, 63 \rbrace`$ has base coordinates $`(n_1(c), n_2(c), n_3(c)) \in \lbrace 0, 1, 2, 3 \rbrace^3`$ via $`c = 16 n_1 + 4 n_2 + n_3`$.
- **Amino-acid channel map:** $`\mathcal{A}`$ with $`N_A = 21`$ states (20 canonical amino acids plus stop `*`). The translation map $`\tau: \mathcal{C} \to \mathcal{A}`$ is loaded dynamically per genome from NCBI `transl_table` annotations across 8 verified tables $`\lbrace 1, 2, 3, 4, 5, 6, 11, 12 \rbrace`$ (`set_genetic_code()`), of which 5 appear in the audited 54–100 RefSeq corpus; discordant records in mixed-table FASTAs are filtered. The sense-codon count $`N_{\mathrm{sense}} = \lvert \lbrace c \in \mathcal{C} : \tau(c) \ne \ast \rbrace \rvert`$ is code-specific (e.g., $`N_{\mathrm{sense}} = 61`$ for tables $`1, 11, 12`$; $`60`$ for table $`2`$; $`62`$ for tables $`3, 4, 5`$; $`63`$ for table $`6`$).
- **Paralog-family holdout protocol:** Isoforms sharing a `gene` / `locus_tag` / `protein_id` are collapsed to the longest valid CDS (*one gene = one vote*), start and stop codons are trimmed (`trim_start_stop=True`), and train/test splits (80/20) are grouped by paralog family (`family_root()`) to prevent sequence-homology leakage.

### 2.2. Empirical Conditional Transition Kernel (Smoothed Markov Matrix)

Given a training corpus of coding sequences with codon-bigram count matrix $`B \in \mathbb{Z}_{\ge 0}^{64 \times 64}`$, where $`B_{ij}`$ counts adjacent in-frame codon transitions $`(c_t = i, c_{t+1} = j)`$, the smoothed 1st-order Markov transition matrix (`rcp()`) is:

```math
P_{\mathrm{emp}}(j \mid i) = \frac{B_{ij} + \alpha}{\sum_{k=0}^{63} B_{ik} + 64\alpha}, \qquad \alpha = 0.1
```

The held-out per-transition empirical log-likelihood (in natural log units, **nats per codon transition**) on a disjoint test set with bigram matrix $`B^{\mathrm{test}}`$ and total transitions $`N_{\mathrm{trans}} = \sum_{i,j} B^{\mathrm{test}}_{ij}`$ is:

```math
\ell_{\mathrm{emp}} = \frac{1}{N_{\mathrm{trans}}} \sum_{i=0}^{63} \sum_{j=0}^{63} B^{\mathrm{test}}_{ij} \ln P_{\mathrm{emp}}(j \mid i)
```

### 2.3. Exact Klein Four-Group ($`V_4`$) Spectral Decomposition

DNA is a double-stranded, antiparallel, directed polymer. Let $`P_\rho \in \lbrace 0, 1 \rbrace^{64 \times 64}`$ be the symmetric involutory permutation matrix of the codon reverse-complement map $`\rho(c) = \mathrm{rc}(c)`$ (so $`(P_\rho)_{ij} = \delta_{i, \rho(j)}`$, $`P_\rho^T = P_\rho`$, and $`P_\rho^2 = I`$). Two commuting orthogonal involutions act naturally on every $`64 \times 64`$ codon-transition matrix $`B`$:

1. **Codon-Order Reversal (Markov Transpose)** $`R`$: reverses transition order $`(i, j) \mapsto (j, i)`$ without reversing intra-codon base order, i.e., $`R(B) = B^T`$.
2. **Antiparallel Duplex Reverse-Complement** $`\rho`$: maps the 6-base codon pair $`(i, j)`$ to its antiparallel Watson–Crick partner $`(\rho(j), \rho(i))`$ on the opposite strand, i.e., $`\rho(B) = P_\rho B^T P_\rho`$, so $`(\rho B)_{ij} = B_{\rho(j), \rho(i)}`$.

Together with the identity $`I`$ and the **codon-wise reverse-complement conjugation** $`C = R \circ \rho`$ acting as $`C(B) = P_\rho B P_\rho`$ (sending $`(i, j) \mapsto (\rho(i), \rho(j))`$ without swapping pair order), these four commuting Frobenius isometries form the **Klein Four-Group**:

```math
V_4 = \lbrace I, R, C, \rho \rbrace \cong \mathbb{Z}/2\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}, \qquad R^2 = C^2 = \rho^2 = I, \qquad R\rho = \rho R = C
```

*(Note: on unframed nucleotide $`k`$-mers, the analogous $`V_4`$ group is generated by full base-wise reversal and full base-wise complementation; on framed codon bigrams, $`R(B) = B^T`$ preserves reading-frame codon integrity while remaining strictly isomorphic to $`V_4`$.)*

Because $`V_4`$ is a finite abelian group of order 4 with four 1-dimensional real characters $`\chi_{\sigma_R, \sigma_\rho}`$ ($`\sigma_R, \sigma_\rho \in \lbrace +1, -1 \rbrace`$, with $`\sigma_C = \sigma_R\sigma_\rho`$), **any** transition matrix $`B`$ decomposes uniquely and orthogonally into four exact spectral subspaces via the self-adjoint projectors:

```math
B^{(\sigma_R, \sigma_\rho)} = \frac{1}{4}\left(B + \sigma_R B^T + \sigma_\rho P_\rho B^T P_\rho + \sigma_R\sigma_\rho P_\rho B P_\rho\right)
```

```math
B = B^{(+,+)} \oplus B^{(+,-)} \oplus B^{(-,+)} \oplus B^{(-,-)}, \qquad \lVert B \rVert_F^2 = \lVert B^{(+,+)} \rVert_F^2 + \lVert B^{(+,-)} \rVert_F^2 + \lVert B^{(-,+)} \rVert_F^2 + \lVert B^{(-,-)} \rVert_F^2
```

| $`V_4`$ Sector | Transpose $`R`$ | Duplex $`\rho`$ | Conjugation $`C`$ | Exact Biological Meaning in Genomics |
| :---: | :---: | :---: | :---: | :--- |
| $`(+, +)`$ | $`+1`$ | $`+1`$ | $`+1`$ | **Static Symmetric Form:** obeys both Chargaff 2nd parity (PR2) and transition-reversal symmetry (reversible duplex-symmetric background) |
| $`(+, -)`$ | $`+1`$ | $`-1`$ | $`-1`$ | **Duplex / Strand Parity Breaking (PR2 Violation):** reversible transitions that differ between coding and template strands |
| $`(-, +)`$ | $`-1`$ | $`+1`$ | $`-1`$ | **Duplex-Symmetric Directional Arrow:** $`5' \to 3'`$ codon-order irreversibility preserved across both strands |
| $`(-, -)`$ | $`-1`$ | $`-1`$ | $`+1`$ | **Chiral Strand-Asymmetric Arrow:** simultaneously strand-asymmetric and transition-irreversible (sensitive to transcription-coupled repair and APOBEC3/chiral mutagenesis) |

This orthogonality is a theorem of finite group representation theory (`EXACT_MATH`): for any $`B \ne 0`$, the four energy fractions $`E_{\sigma_R, \sigma_\rho} = \lVert B^{(\sigma_R, \sigma_\rho)} \rVert_F^2 / \lVert B \rVert_F^2`$ sum identically to $`1`$ with zero free parameters and zero random numbers.

---

## 3. Geometric Form vs. Informational Program Metrics

### 3.1. The 32 Mirror Pairs & Mirror $`L_1`$ Asymmetry (`mirror_l1_asymmetry`)

Because codon length 3 is odd, the reverse-complement involution $`\rho(c) = \mathrm{rc}(c)`$ has **no fixed points** ($`\rho(c) \ne c`$ for all $`c \in \mathcal{C}`$) and partitions the 64 codons into exactly 32 unordered mirror pairs (`N_MIRROR_PAIRS = 32`).

Let $`f(c) = \frac{1}{N}\sum_{t=1}^{N} \mathbf{1}[c_t = c]`$ be the empirical codon frequency in a sequence. The **Mirror $`L_1`$ Asymmetry** is the total variation distance between $`f`$ and $`f \circ \rho`$ (deviation from Chargaff's Second Parity Rule / PR2 at the codon level):

```math
A_{\mathrm{mirror}} = \frac{1}{2} \sum_{c=0}^{63} \left\lvert f(c) - f(\rho(c)) \right\rvert = \sum_{k=1}^{32} \left\lvert f(c_k) - f(\rho(c_k)) \right\rvert \in [0, 1]
```

- $`A_{\mathrm{mirror}} = 0`$ indicates exact trinucleotide PR2 balance (typical of long intronic/intergenic DNA).
- Elevated $`A_{\mathrm{mirror}} > 0`$ measures strand symmetry breaking driven by protein-coding selection and transcription-coupled repair in mature exons.

### 3.2. Entropies, Markov Flow Asymmetry & Composition

- **64-Codon Shannon Entropy (`codon_entropy_bits`):**

  ```math
  H_{64} = -\sum_{c : f(c) > 0} f(c)\log_2 f(c) \in [0, 6] \text{ bits}
  ```

- **32-Mirror-Pair Entropy (`mirror_pair_entropy_bits`):** Let $`p_k = f(c_k) + f(\rho(c_k))`$ for each unordered mirror pair $`k \in \lbrace 1, \dots, 32 \rbrace`$:

  ```math
  H_{32} = -\sum_{k : p_k > 0} p_k\log_2 p_k \in [0, 5] \text{ bits}
  ```

- **Markov Flow Asymmetry (`flow_asymmetry_frob`):** For any non-zero non-negative count matrix $`B \in \mathbb{Z}_{\ge 0}^{64 \times 64}`$ (where $`B_{ij} B_{ji} \ge 0`$ guarantees the $`\sqrt{2}`$ upper bound), measures total $`5' \to 3'`$ transition-reversal breaking and links directly to the $`R = -1`$ odd $`V_4`$ energy:

  ```math
  \mathcal{F}_{\mathrm{asym}} = \frac{\lVert B - B^T \rVert_F}{\lVert B \rVert_F} = 2\sqrt{E_{(-,+)} + E_{(-,-)}} \in [0, \sqrt{2}]
  ```

- **Stop Density (`stop_density_per_100`):** Stop triplets per 100 codons ($`\approx 0`$ in true internal coding exons; $`3/64 \times 100 \approx 4.69`$ per 100 in uniform random DNA under the standard genetic code).
- **$`\mathrm{GC}`$ and $`\mathrm{GC}_3`$:** Total G+C nucleotide fraction and 3rd-codon-position G+C fraction.

---

## 4. The 10-Model / 8-Level Conditional Syntax Stack ($`H_0`$–$`H_7`$) & Two-Sided Screen

Every analytical syntax residual $`\Delta_k = \ell_{\mathrm{emp}} - \ell_{H_k}`$ (in nats per codon transition) measures the out-of-sample predictive gain of the empirical $`64 \times 64`$ codon-pair Markov model over null baseline $`H_k`$.

> **Zero-RNG vs. Seeded-Cross-Validation Boundary:** The entire **Analytical Null Tower ($`H_0`$–$`H_{3b}`$, $`M_0`$–$`M_2`$, $`16 \times 16`$ Screen, Beyond-$`M_2`$, Klein $`V_4`$)** and all pipelines in **Parts IV–VI** are strictly **Zero-RNG** (pure deterministic matrix/count algebra). Optional permutation controls ($`H_4`$–$`H_7`$) and gene-level 95% bootstrap confidence intervals ($`\mathrm{CI}_{\mathrm{low}}(\Delta_k) > 0`$) in **Parts I–II** use fixed-seed deterministic PRNG solely as secondary cross-validation.

### 4.1. Exact Analytical Null Tower ($`H_0`$–$`H_{3b}`$, Strictly Zero-RNG)

| Null ID | Metric Symbol | Exact Factorized Baseline $`P_{H_k}(j \mid i)`$ | Confounder Eliminated |
| :--- | :--- | :--- | :--- |
| $`H_0`$ | $`\Delta_0`$ (`d0`) | $`P_{\mathrm{marg}}(j)`$ (i.i.d. codon frequencies) | Global codon usage bias (CUB), GC, and $`\mathrm{GC}_3`$ composition |
| $`H_1`$ | $`\Delta_1`$ (`d1`) | $`P(j \mid n_3(i))`$ (conditioned on last base of codon $`i`$) | Inter-codon boundary dinucleotide effects (e.g., $`\mathrm{C}_3\text{--}\mathrm{G}_1`$ CpG depletion) |
| $`H_2`$ | $`\Delta_2`$ (`d2`) | $`P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P(j \mid \tau(j))`$ | Amino-acid dipeptide bias + independent synonymous choice |
| $`H_{2b}`$ | $`\Delta_{2b}`$ (`d2b`) | $`P_{\mathrm{emp}}(\tau(j) \mid i) \cdot P(j \mid \tau(j))`$ *(see exact chain-rule note below)* | Full codon-to-next-AA dependence $`P(\tau(j) \mid i)`$, isolating **pure synonymous codon-pair coupling** $`\ln \frac{P_{\mathrm{emp}}(j \mid i, \tau(j))}{P(j \mid \tau(j))}`$ |
| $`H_3`$ | $`\Delta_3`$ (`d3`) | $`P_{\mathrm{nt}}(n_1(j) \mid n_3(i)) \cdot P_{\mathrm{nt}}(n_2(j) \mid n_1(j)) \cdot P_{\mathrm{nt}}(n_3(j) \mid n_2(j))`$ | Folded 1st-order dinucleotide Markov background ($`M_1`$) |
| $`H_{3b}`$ | $`\Delta_{3b}`$ (`d3b`) | $`P_{\mathrm{tri}}(n_1(j) \mid n_2(i), n_3(i)) \cdot P_{\mathrm{tri}}(n_2(j) \mid n_3(i), n_1(j)) \cdot P_{\mathrm{tri}}(n_3(j) \mid n_1(j), n_2(j))`$ | Folded 2nd-order nucleotide trigram ($`M_2`$) DNA context (strictest local composition control) |

**Exact Chain-Rule Decomposition of $`\Delta_2`$ (Preventing $`H_{2b}`$ vs. $`H_5`$ Confusion):**
By the chain rule, $`P_{\mathrm{emp}}(j \mid i) = P_{\mathrm{emp}}(\tau(j) \mid i) \cdot P_{\mathrm{emp}}(j \mid i, \tau(j))`$, which partitions $`\Delta_2 = \ell_{\mathrm{emp}} - \ell_{H_2}`$ orthogonally into two non-overlapping components:

```math
\underbrace{\ln \frac{P_{\mathrm{emp}}(j \mid i)}{P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P(j \mid \tau(j))}}_{\Delta_2} = \underbrace{\ln \frac{P_{\mathrm{emp}}(\tau(j) \mid i)}{P_{\mathrm{AA}}(\tau(j) \mid \tau(i))}}_{\text{Codon } i \to \text{next AA } \tau(j)} + \underbrace{\ln \frac{P_{\mathrm{emp}}(j \mid i, \tau(j))}{P(j \mid \tau(j))}}_{\text{Pure synonymous codon-pair coupling}}
```

- Subtracting $`H_{2b}`$ ($`P_{\mathrm{emp}}(\tau(j) \mid i) \cdot P(j \mid \tau(j))`$) from $`P_{\mathrm{emp}}`$ — equivalently, comparing the $`H_5`$ generative model $`M_{2b}(j \mid i) = P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P_{\mathrm{emp}}(j \mid i, \tau(j))`$ against $`H_2`$ — isolates the second term (pure synonymous codon-pair coupling).
- **Stop-codon & phase note on $`H_3, H_{3b}`$:** Because trimmed internal CDSs contain 0% stop codons whereas unnormalized nucleotide Markov models assign $`\approx 3\text{--}5`$% mass to stop triplets (up to $`+0.046`$ nats/codon baseline offset), any audit of $`\Delta_3, \Delta_{3b}`$ must explicitly record whether $`P_{\mathrm{nt}}, P_{\mathrm{tri}}`$ are frame-pooled or frame-specific ($`3 \to 1`$, $`1 \to 2`$, $`2 \to 3`$) and whether probabilities are renormalized over the $`N_{\mathrm{sense}}`$ sense codons.

### 4.2. The Two-Sided $`16 \times 16`$ Dinucleotide Screen & Beyond-$`M_2`$ Geometry

In Parts III–VI (`codon-torus-syntax`, `human-t2t-torus-atlas`, `longevity-codon-torus`), cross-codon transitions are further conditioned on the **Two-Sided $`16 \times 16`$ Dinucleotide Screen** — the exact 4-base inter-codon interface $`w(i, j) = \big(n_2(i), n_3(i), n_1(j), n_2(j)\big) \in \mathcal{B}^4`$ formed by the 16 possible 2-base suffixes of codon $`i`$ and 16 possible 2-base prefixes of codon $`j`$ (256 boundary states).

- **Isochore-Free Screen Memory:** Conditioning on $`w(i, j)`$ removes global isochore GC shifts, dinucleotide biases (CpG depletion, TpA avoidance), and local 3–4-mer boundary context, isolating long-span cross-codon dependence between outer bases $`n_1(i)`$ and $`n_3(j)`$:

  ```math
  I_{\mathrm{screen}} = I\left(n_1(c_t) \thinspace ; \thinspace n_3(c_{t+1}) \thinspace \middle| \thinspace n_2(c_t), n_3(c_t), n_1(c_{t+1}), n_2(c_{t+1})\right)
  ```

- **Beyond-$`M_2`$ Residual & Alignment-Free Phylogeny (`cos_Beyond-M2`):** Let $`R^{(X)} \in \mathbb{R}^{64 \times 64}`$ denote species $`X`$'s Beyond-$`M_2`$ codon-pair transition residual (deviation of $`P_{\mathrm{emp}}`$ from the order-2 nucleotide baseline $`P_{M_2}`$, restricted to sense-codon transitions). Alignment-free cross-species similarity is the exact Frobenius cosine:

  ```math
  \cos_{\mathrm{Beyond}\text{-}M_2}(X, Y) = \frac{\langle R^{(X)}, R^{(Y)} \rangle_F}{\lVert R^{(X)} \rVert_F \thinspace \lVert R^{(Y)} \rVert_F} \in [-1, 1]
  ```

  For example, in `longevity-codon-torus`, *C. elegans* forms a near-orthogonal island ($`\cos_{\mathrm{Beyond}\text{-}M_2} \in [-0.147, +0.009]`$) relative to all 17 sampled vertebrates.

### 4.3. Surrogate & Permutation Cross-Validation Nulls ($`H_4`$–$`H_7`$, Seeded-Deterministic)

For every surrogate control $`k \in \lbrace 4, 5, 6, 7 \rbrace`$, the residual is defined with uniform sign convention $`\Delta H_k = \ell_{\mathrm{real}} - \overline{\ell}_{\mathrm{surr}, k}`$ (positive values mean real genes outperform the null surrogates):

- **$`H_4`$ — Block-Shuffle Control ($`\Delta H_4(L)`$):** Permutes contiguous blocks of $`L \in \lbrace 3, 10, 29, 30, 100 \rbrace`$ codons within each test gene to test medium-range sequential order.
- **$`H_5`$ — AA-Preserving Generative Surrogate ($`\Delta H_5`$ & Cross-Species $`\Delta H_{5,\mathrm{transfer}}`$):** Fixes the 1st codon and 100% of the encoded amino-acid sequence of every test gene, generating synthetic synonymous sequences sequentially from $`P_{\mathrm{emp}}(c_{t+1} \mid c_t, \tau(c_{t+1}))`$. In cross-species transfer, surrogates generated by the *source* species kernel are scored alongside real target genes under the *target* species kernel.
- **$`H_6`$ — Within-Gene Synonymous Shuffle ($`\Delta H_6`$):** Permutes synonymous codons **inside each individual gene**, preserving 100% of the protein sequence **and** 100% of every gene's exact codon counts, $`\mathrm{GC}_3`$, and CAI — isolating pure sequential codon-order syntax.
- **$`H_7`$ — Mirror-Pair-Preserving Shuffle ($`\Delta H_7`$):** Inside each gene, shuffles codons only among positions sharing the same unordered mirror pair $`k \in \lbrace 1, \dots, 32 \rbrace`$, preserving static mirror-pair counts while destroying directed order.

---

## 5. Human T2T Atlas, Splicing, Virome & Cancer Mutagenesis Definitions

### 5.1. Whole-Chromosome T2T-CHM13v2.0 Atlas (`human-t2t-torus-atlas`)
- **Toric Disk Atlas:** Windowed evaluation of Klein $`V_4`$ PR2 symmetry breaking, $`16 \times 16`$ screen memory, and multi-lag triplet transitions across all 24 gapless Human T2T-CHM13v2.0 chromosomes (3.12 Gb / 3,117,275,501 bp, `NC_060925.1`–`NC_060948.1`).
- **Kittler–Illingworth Satellite Partitioning:** Unsupervised minimum-error Gaussian histogram thresholding separating the **2.813 Gb non-satellite euchromatic compartment** from ~0.30 Gb of tandem centromeric/pericentromeric satellite repeats (including 171 bp $`\alpha`$-satellite and HSat arrays).
- **Multi-Lag Triplet Arrow ($`d = 6`$ bp & $`d = 171`$ bp):** Exact decomposition of non-adjacent triplet transition irreversibility $`\mathcal{F}_{\mathrm{asym}}(d)`$ by spacing $`d`$ across the 2.813 Gb non-satellite genome, revealing spaced palindromes (`CCA-TGG`, 6.47% of signal at $`d = 6`$ bp) and the **internal Alu architecture** — specifically the canonical 171 bp spacing between the Alu central linker motif (`CTCTACT`, consensus nt ~111) and its $`3'`$ poly(A) tail (nt ~282), which generates 25.36% of the non-satellite genomic arrow at $`d = 171`$ bp *(distinct from the 171 bp $`\alpha`$-satellite centromeric monomer removed by Kittler–Illingworth partitioning)*.

### 5.2. Splicing, Mutability & Biotech Recoding (`codon-torus-syntax`)
- **Four-State Intron/Exon Comparison:** Every multi-exon human RefSeqGene (`TP53` `NG_017013.2`, `BRCA1`, `KRAS`, `GAPDH`, etc.) is scored against the human genome-wide kernel in four states: (1) `final_exons_only` (mature spliced CDS), (2) `full_gene_with_introns_f0` (unspliced pre-mRNA, frame 0), (3) `full_gene_with_introns_3f` (unspliced pre-mRNA evaluated across all 3 reading frames 0, 1, 2 so frameshifts cannot explain syntax loss), and (4) `introns_only` (excised introns).
- **Splice-Junction Phase Reconstruction (`splice_ll_advantage`):** For intron $`k`$ between $`\mathrm{Exon}_k`$ and $`\mathrm{Exon}_{k+1}`$ (phase $`p \in \lbrace 0, 1, 2 \rbrace`$), compares the log-likelihood gain over $`H_0`$ of the spliced junction codon pair $`(c_1, c_2)`$ against the unspliced boundary pair $`(u_1, u_2)`$:

  ```math
  \Delta\ell_{\mathrm{junc}}(k) = \left[\ln P_{\mathrm{emp}}(c_2 \mid c_1) - \ln P_{\mathrm{marg}}(c_2)\right] - \left[\ln P_{\mathrm{emp}}(u_2 \mid u_1) - \ln P_{\mathrm{marg}}(u_2)\right]
  ```

  *(Implementation audit note: because canonical `GT` 5' splice donors frequently generate stop triplets in unspliced Phase 1/2 pairs $`(u_1, u_2)`$, stop-codon transitions must be handled consistently without symmetric-$`\alpha`$ denominator distortion.)*

- **Sense-Codon Markov Mutability Rank (`markov_mutability_rank_61`):** For an internal codon position $`t`$ flanked by $`(c_{t-1}, c_{t+1})`$, computes the exact 1st-order Markov log-posterior score $`s(c) = \ln P_{\mathrm{emp}}(c \mid c_{t-1}) + \ln P_{\mathrm{emp}}(c_{t+1} \mid c)`$ across all $`N_{\mathrm{sense}}`$ sense codons ($`61`$ in the standard nuclear genetic code):

  ```math
  \mathrm{Rank}_{61}(t) = 1 + \sum_{c \in \mathcal{C}_{\mathrm{sense}}} \mathbf{1}\left[s(c) > s(c_t^{\mathrm{WT}})\right] \in \lbrace 1, \dots, 61 \rbrace
  ```

  *(Note: $`\mathrm{Rank}_{61}`$ reflects combined amino-acid rarity and synonymous transition fit; evaluating the rank within $`\tau(c_t^{\mathrm{WT}})`$'s synonymous family isolates pure synonymous frustration.)*

- **Biotech Max-CAI Crash (`build_max_cai_sequence()`):** Deterministic synonymous recoding replacing every codon $`c`$ with $`\arg\max_{c' : \tau(c') = \tau(c)} P_{\mathrm{marg}}(c')`$, preserving 100% of the protein sequence while collapsing $`H_{64}`$ and degrading native codon-pair syntax $`\Delta_{2b}`$.

### 5.3. Virome Immune Evasion & COSMIC Oncogenomics (`virome-oncogenomics-torus`)
- **ZAP/CpG vs. APOBEC3 Evasion Axes:** Quantifies how 33 NCBI RefSeq human/animal viruses navigate host innate immunity on $`T_4^3`$ via two orthogonal compositional/transition axes: inter- and intra-codon $`\mathrm{CpG}`$ depletion (evading host zinc-finger antiviral protein ZAP) versus $`\mathrm{TCW}`$ ($`\mathrm{W} \in \lbrace \mathrm{A}, \mathrm{T} \rbrace`$) motif depletion and strand asymmetry (evading host APOBEC3 cytidine deaminases).
- **COSMIC Chiral Mutagenesis:** Projects empirical somatic single-base substitution (SBS) mutation-delta matrices $`\Delta B = B_{\mathrm{mut}} - B_{\mathrm{WT}}`$ across 28 human cancer loci on T2T-CHM13v2.0 onto the Klein $`V_4`$ odd/chiral subspaces $`B^{(-,+)}, B^{(-,-)}`$ to test whether cancer mutagenesis preferentially degrades native coding syntax.

---

## 6. Direct Response to Peer-Review Questions: Longevity Mechanisms, Archelosaurian Stasis & Mandatory Controls

This section directly addresses **how toric genomic patterns could relate to longevity and biophysical stability** (Kevin McKernan's Question #2 & Dr. Jack Kruse's biophysical inquiry), **how biological utility must be established against confounders** (Kevin McKernan's Question #3), and **visual comparative auditability** (Christophe Chauprade's Aldabra giant tortoise benchmark).

### 6.1. Strict Epistemic Boundary: Measurement vs. Causality
- **What is ALREADY established (`EMPIRICAL_TEST`):** Deterministic, zero-RNG differences in Klein $`V_4`$ symmetry sectors, Beyond-$`M_2`$ transition syntax, and multi-lag memory decay across 30 raw NCBI RefSeq animal genomes — including tight transition conservation across Archosauria and its sister clade Testudines (**Archelosaurian Stasis**, exemplified by the Aldabra giant tortoise *Aldabrachelys gigantea*) and five distinct genomic architectures across long-lived clades.
- **What is NOT yet claimed as proven causality (`OPEN_CONJECTURE`):** Cross-species correlation between a toric genomic metric and maximum lifespan ($`T_{\max}`$) does **not** by itself prove that the pattern *causes* longevity. Demonstrating biological utility requires mechanistic hypotheses plus confounder-eliminating controls.

### 6.2. Three Testable Biophysical Mechanisms (Cause vs. Evolutionary Readout)
1. **Somatic Mutation Buffering & DNA Repair Fidelity:** Tightly constrained local transition geometry and high non-coding duplex symmetry (low PR2 violation $`A_{\mathrm{mirror}}`$) may either directly reduce replication-slippage / double-strand-break susceptibility *or* act as an evolutionary readout ("fossil record") of superior DNA-repair fidelity and low replication-error rates over evolutionary time. *Direct quantitative test:* correlate species-level $`V_4`$ and Beyond-$`M_2`$ indices against empirically measured cross-species **somatic mutation rates per year** (e.g., Cagan et al., *Nature* 2022) and compare CDS vs. intronic/intergenic compartments within each species.
2. **Suppression of Mutagenic Deamination & Oxidative Hotspots:** Specific codon-pair avoidances captured by $`\Delta_{2b}`$, $`\Delta_{3b}`$, and the $`16 \times 16`$ screen suppress high-mutability junctions (methylated $`\mathrm{CpG} \to \mathrm{TpG}`$ deamination sites, APOBEC3 $`\mathrm{TCW}`$ targets, and oxidative G-runs) inside critical tumor-suppressor and genome-maintenance loci (`TP53`, `BRCA1`, `RB1`, `ATM`).
3. **Translational Cadence & Long-Term Proteostasis:** Synonymous codon-pair syntax ($`\Delta H_6`$, Beyond-$`M_2`$) modulates ribosome elongation kinetics, mRNA secondary-structure thermodynamics, and co-translational folding; maintaining a low-frustration translational program reduces cumulative protein misfolding and proteotoxic aggregate load over multi-decade lifespans.
4. **Why Multiple Strategies Exist (No Naive Single Scalar):** Long-lived lineages did not evolve one identical sequence trick; our comparative atlas identifies **five distinct evolutionary genomic strategies** (including slow-clock Archelosaurian/Testudine stasis vs. mammalian/cetacean DNA-repair optimization vs. invertebrate/regenerative architectures).

### 6.3. Five Mandatory Confounder & Falsification Controls (Establishing Utility)
To verify whether longevity-associated toric signatures carry genuine biological signal — rather than being artifacts of GC content, effective population size ($`N_e`$), GC-biased gene conversion (gBGC), metabolic rate / generation time, body mass, or shared ancestry — every claim must pass five explicit, public controls:

1. **Isochore, GC & Trigram Screen Removal:** Evaluate every species using **Isochore-Free Screen Memory** ($`I_{\mathrm{screen}}`$), $`\Delta_{3b}`$ (Beyond-$`M_2`$), and within-gene synonymous shuffles ($`\Delta H_6`$) so global GC / $`\mathrm{GC}_3`$ differences are stripped out identically.
2. **Phylogenetically Independent Contrasts (PIC), Allometry & Clock Controls:** Regress toric metrics against **body-mass-corrected lifespan residuals** (Longevity Quotient, $`\mathrm{LQ}`$) via phylogenetically independent contrasts (PIC), explicitly stratifying endotherms vs. ectotherms and controlling for generation time / neutral substitution rate ($`N_e`$ and molecular-clock effects).
3. **Matched Within-Clade Longevity Pairs (Controlling Mass, $`N_e`$, and Thermoregulation):** Compare extreme long-lived genomes directly against short-lived relatives inside the same taxonomic group:
   - *Archelosauria vs. Squamata:* **Aldabra giant tortoise** (*Aldabrachelys gigantea*, $`T_{\max} > 150`$ yr) vs. short-lived squamates;
   - *Rodents (mass-matched ~25–35 g endotherms):* **Naked mole-rat** (*Heterocephalus glaber*, $`T_{\max} > 30`$ yr) vs. **Mouse** (*Mus musculus*, $`T_{\max} \approx 4`$ yr);
   - *Small-bodied long-lived mammals vs. large cetaceans:* **Bowhead whale** (*Balaena mysticetus*, $`T_{\max} > 200`$ yr) & **Human** (and, as expanded, long-lived bats *Myotis*) vs. short-lived ungulates/rodents.
4. **Within-Species Coding vs. Non-Coding Neutral Control:** Contrast CDS Beyond-$`M_2`$ and $`V_4`$ signatures against matched intronic/intergenic sequences from the *same* genome to separate translation-specific coding selection from genome-wide mutation spectra or gBGC.
5. **Somatic Breakdown Cross-Check (Cancer & Aging):** Test directly in `virome-oncogenomics-torus` whether real somatic driver mutations (COSMIC `TP53` / `KRAS` / 28 cancer loci) preferentially degrade the same Beyond-$`M_2`$ and $`V_4`$ features conserved in long-lived species.

> **Falsification Rule:** Any longevity association that fails to retain statistical significance ($`p < 0.05`$ and Benjamini–Hochberg FDR $`q < 0.05`$ across tested metrics) after $`16 \times 16`$ screen / Beyond-$`M_2`$ normalization, body-mass residualization ($`\mathrm{LQ}`$), and phylogenetic contrast correction (PIC) is logged openly as a **`NULL_RESULT`** in the repository.

### 6.4. Visual Clarity Roadmap (Addressing Christophe Chauprade's Three Requests)
To make the entire comparative architecture immediately auditable without reading raw JSON tables, the next release of `longevity-codon-torus` adds three interactive HTML views:
1. **Complete Comparative Map:** All 30 animal genomes plotted in Beyond-$`M_2`$ / Klein $`V_4`$ space with clade clusters and confounder-adjusted overlays;
2. **Per-Species Toric Card:** Dedicated interactive profile per species (explicitly featuring the **Aldabra giant tortoise** alongside bowhead whale, naked mole-rat, human, and *C. elegans*);
3. **Comparative Longevity Clock / Timeline:** Unified evolutionary timescale mapping maximum lifespan ($`T_{\max}`$), Longevity Quotient ($`\mathrm{LQ}`$), and multi-lag toric memory decay across clades.

---

## 7. Seven-Tier Epistemic Status Taxonomy (Anti-Numerology Guardrails)

| Status Tag | Strict Operational Definition | Allowed as Proven Prediction? |
| :--- | :--- | :---: |
| `EXACT_MATH` | Algebraic, group-theoretic, or combinatorial identity verified by proof and startup self-tests (e.g., 32 mirror pairs, Klein $`V_4`$ Parseval identity, $`\mathrm{df} = (N_{\mathrm{sense}} - 1)^2 = 3600`$ for standard 61-sense-codon codes). | Yes |
| `DERIVED_FROM_POSTULATES` | Deductive consequence of explicitly numbered postulates with `external_reference = None`. | Yes |
| `EMPIRICAL_TEST` | Deterministic, out-of-sample measurement on public databases (NCBI RefSeq, T2T-CHM13v2.0, COSMIC) with explicit statistical bounds. | No (Observation) |
| `NULL_RESULT` | Test where the hypothesized signal fails to survive its analytical, phylogenetic, or compositional control — **always published openly**. | No (Falsification) |
| `ANSATZ_DIAGNOSTIC` | Exploratory heuristic, singleton match, or unconfirmed parameter combination. | No |
| `VISUAL_RHYME` | Qualitative cross-scale structural analogy; explicitly **not** evidence or a derivation. | No |
| `OPEN_CONJECTURE` | Mechanistic or evolutionary hypothesis requiring experimental or phylogenetic validation. | No |

---

## 8. Reproducing Every Definition Directly from Code

Every mathematical definition in this lexicon is 100% open-source, deterministic, and verifiable on a consumer laptop:

```bash
# 1. Core Codon-Torus Syntax & Intron/Exon / Biotech Max-CAI Audit (codon-torus-syntax)
python3 super_codon_proof_v14_8.py --self-test
python3 super_codon_proof_v14_8.py --p53-audit
python3 super_codon_proof_v14_8.py --chimera-audit
python3 super_codon_proof_v14_8.py --full-only --include-extended

# 2. Companion Zero-RNG Repositories (Parts IV–VI)
#    Part IV (Human T2T 3.12 Gb):    https://github.com/Dr-Logvinovich/human-t2t-torus-atlas
#    Part V  (Virome & COSMIC):      https://github.com/Dr-Logvinovich/virome-oncogenomics-torus
#    Part VI (30-Species Longevity): https://github.com/Dr-Logvinovich/longevity-codon-torus
```

---
*Open science. Exact definitions. Zero-RNG analytical controls. Zero black boxes.*
