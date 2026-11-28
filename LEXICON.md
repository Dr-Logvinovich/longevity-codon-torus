# LEXICON.md — Unified Formal Glossary, Klein $`V_4`$ Spectral Algebra & Bioinformatics Translation Guide

> **Scope:** Complete, code-verified 1-to-1 mathematical and bioinformatics specification for the entire four-repository **Double-Stranded Codon Torus** research ecosystem (**Parts I–VI**): `codon-torus-syntax`, `human-t2t-torus-atlas`, `virome-oncogenomics-torus`, and `longevity-codon-torus` (`v1.5.0`, **64/64** Zero-RNG self-tests passing in CI).
>
> **Context & Peer-Review Trigger:** Written directly in response to constructive questions raised by **Kevin McKernan**, **Dr. Jack Kruse**, and **Christophe Chauprade** (November 2026) requesting:
> 1. Exact, unambiguous, code-linked definitions for every non-standard term (mapping each geometric/biophysical concept to standard molecular biology and information theory);
> 2. A clear mechanistic explanation of how toric genomic patterns could relate to longevity and biophysical sequence stability (strictly separating measured facts from untested causal hypotheses);
> 3. Strict statistical, evolutionary, and biological controls establishing which longevity signals survive confounder removal (`EMPIRICAL_TEST`) and which fail (`NULL_RESULT`).
>
> **Authors:** Victor Logvinovich (ORCID: `0009-0007-2040-6955`) & Jean-Claude Perez (ORCID: `0000-0001-6446-2042`)

---

## Core Design Principle (The Zero-Ambiguity Rule)

No custom term anywhere in this four-repository ecosystem is valid unless it maps 1-to-1 to:
1. **An exact closed-form mathematical definition** implemented verbatim in our open-source Python engines (zero hidden parameters, zero black boxes);
2. **A standard molecular biology, bioinformatics, or information-theory counterpart**;
3. **An explicit epistemic label** separating pure mathematical identities (`EXACT_MATH`), out-of-sample measurements on public NCBI/COSMIC databases (`EMPIRICAL_TEST` / `NULL_RESULT`), and testable biological hypotheses (`OPEN_CONJECTURE`).

### Unified Four-Repository Architecture (Parts I–VI)

| Part | Repository | Scope & Public Datasets Audited | Core Mathematical Layer |
| :--- | :--- | :--- | :--- |
| **Parts I–III** | [`codon-torus-syntax`](https://github.com/Dr-Logvinovich/codon-torus-syntax) | 54–100 NCBI RefSeq genomes (approx. 521k genes, 5 observed genetic codes across 8 verified NCBI tables); `TP53`/RAS intron–exon splicing; `BNT162b2` / `mRNA-1273` & Max-CAI recoding | Codon Torus $`T_4^3`$, 10-Model / 8-Level Null Stack ($`H_0`$–$`H_7`$, incl. $`H_{2b}, H_{3b}`$), Zero-RNG Analytical Tower, $`16 \times 16`$ Dinucleotide Screen, Klein $`V_4`$ |
| **Part IV** | [`human-t2t-torus-atlas`](https://github.com/Dr-Logvinovich/human-t2t-torus-atlas) | Complete Human T2T-CHM13v2.0 genome (all 24 chromosomes, 3.12 Gb / 3,117,275,501 bp; 2.813 Gb non-satellite euchromatin) | Whole-chromosome Klein $`V_4`$ (`1056+1024+1024+992`), Kittler–Illingworth BIC partitioning, $`\Pi_{\mathrm{env}}`$ (`496+3600`), WLS Jackknife Hurst, WW–SS antiphase, LRV-PELT |
| **Part V** | [`virome-oncogenomics-torus`](https://github.com/Dr-Logvinovich/virome-oncogenomics-torus) | 33 NCBI RefSeq viruses; 28 human cancer loci on T2T-CHM13v2.0 (COSMIC SBS); synthetic mRNA constructs | Viral mimicry, APOBEC3 vs. ZAP/CpG immune evasion axes, exact COSMIC Jacobians, degree-6 kataegis polynomial & `705/256` barrier |
| **Part VI** | [`longevity-codon-torus`](https://github.com/Dr-Logvinovich/longevity-codon-torus) | **30 animal genomes** (`EXTREMES30_PANEL`: 17 mortal vertebrates + 13 invertebrates, spanning $`0.06`$ yr *C. elegans* to $`507`$ yr *Arctica islandica*, $`190`$ yr Aldabra giant tortoise & biologically immortal *Hydra* / *Turritopsis*) + 30 Jonathan longevity orthologs; Zero-RNG `v1.5.0` (**64/64** self-tests) | Sauropsid Silence Law (`THM-L8d`), 17-pair Toric Evolutionary Slowdown Clock, Amniote Hurst bifurcation (`THM-L5d`), `447/512` & `1/32` isotropy quanta (`THM-L8b/c`), Mammalian $`M_2`$ overshoot (`THM-L8e`), FWL & BH-FDR controls |

---

## 1. Master 1-to-1 Bioinformatics Translation Table

Every custom term across Parts I–VI maps directly to its standard bioinformatics counterpart and exact Python identifier:

| Ecosystem Term | Standard Bioinformatics / Statistics Equivalent | Exact Code Identifier & Repo | Epistemic Status |
| :--- | :--- | :--- | :--- |
| **Double-Stranded Codon Torus** ($`T_4^3`$) | Discrete 64-element triplet/codon state space $`(\mathbb{Z}/4\mathbb{Z})^3`$ equipped with Watson–Crick reverse-complement involution $`\rho`$ | `TRIPLETS` / `CODONS`, `MIRROR` / `_RC_PARTNER` (All 4 repos) | `EXACT_MATH` |
| **Duplex Mirror Fibration (32 Mirror Pairs)** | Exact 2-to-1 quotient map collapsing the 64 codons into 32 unordered Watson–Crick reverse-complement pairs $`\lbrace c, \rho(c) \rbrace`$ | `MIRROR_PAIR_ID`, `N_MIRROR_PAIRS = 32` (`codon-torus-syntax`) | `EXACT_MATH` |
| **Geometric Form** | Static, order-independent strand-symmetry and compositional invariants (Chargaff 2nd parity / PR2 balance, GC, $`\mathrm{GC}_3`$, $`W_{++} \oplus W_{+-}`$) | `compute_geometric_form_metrics()` (`codon-torus-syntax`) | `EMPIRICAL_TEST` |
| **Informational Program** | Directed, $`5' \to 3'`$ sequential syntax and transition irreversibility ($`W_{-+} \oplus W_{--}`$, $`\Delta_{2b}`$, $`\Delta_{3b}`$, $`\Delta H_5`$–$`\Delta H_7`$) | `flow_asymmetry_frob`, `deltas()`, `klein_v4_pr2_audit()` (All 4 repos) | `EMPIRICAL_TEST` |
| **Klein Four-Group** ($`V_4 = \lbrace I, T, R, S \rbrace`$) **Spectral Algebra** | Exact orthogonal decomposition of any $`64 \times 64`$ pair probability matrix $`M = B/N`$ under transpose $`T`$, antiparallel duplex RC $`R`$ (PR2), and mirror swap $`S = TR`$ into **1056 + 1024 + 1024 + 992 = 4096** dimensions | `klein_v4_pr2_audit()` (`W_pp`, `W_pm`, `W_mp`, `W_mm`) (Parts III–VI) | `EXACT_MATH` |
| **U-Statistic Debiasing** ($`u_{++}, u_{+-}, u_{-+}, u_{--}`$) | Exact finite-sample unbiased estimators of $`\lVert W_\varepsilon \rVert_F^2`$ removing $`O(1/N)`$ multinomial length bias across short genes vs. 400-Mb chromosomes | `norm2_W_mp_unb`, `norm2_W_mm_unb`, `klein_energy_sd_from_null()` (Parts IV–VI) | `EXACT_MATH` |
| **PR2-Compliant Directed Share (`PR2-ok %`)** | Fraction of unbiased time-irreversible energy lying in the PR2-symmetric directed subspace $`W_{-+}`$ rather than the chiral PR2-breaking subspace $`W_{--}`$ | `time_PR2_compliant_share_unb` (`euch_PR2_ok_unb`) (Parts IV–VI) | `EMPIRICAL_TEST` |
| **Mirror** $`L_1`$ **Asymmetry** | Half-$`L_1`$ (total variation) deviation from Chargaff's Second Parity Rule (PR2): across 32 single-codon mirror pairs (`mirror_l1_asymmetry`) or the full $`64 \times 64`$ triplet-pair matrix (`A_PR2_L1`) | `mirror_l1_asymmetry` (Parts I–III), `A_PR2_L1` (Parts IV–VI) | `EMPIRICAL_TEST` |
| **Markov Flow Asymmetry** | Total $`5' \to 3'`$ transition irreversibility between $`B`$ and $`B^T`$: normalized Frobenius distance (`flow_asymmetry_frob`) or half-$`L_1`$ total variation (`A_time_L1`) | `flow_asymmetry_frob` (Parts I–III), `A_time_L1` (Parts IV–VI) | `EMPIRICAL_TEST` |
| **Super-Codon Conditional Syntax** ($`\Delta_0 \dots \Delta_{3b}`$) | Held-out log-likelihood gain (nats/codon) of 1st-order codon-pair Markov matrix $`P_{\mathrm{emp}}(c_{t+1} \mid c_t)`$ over nested analytical nulls $`H_0`$–$`H_{3b}`$ | `deltas()` (`d0`..`d3b`) (`codon-torus-syntax`) | `EMPIRICAL_TEST` |
| **Two-Sided** $`16 \times 16`$ **Dinucleotide Screen &** $`I_{\mathrm{nonbr}}^{\mathrm{MM}}`$ | Exact 4-term MI split $`I_{CC} = I_{\mathrm{bridge}} + D_{5'\mathrm{lead}} + D_{3'\mathrm{wobble}} + D_{1\leftrightarrow 3}`$ conditioning on the 4-base interface $`(n_2(i), n_3(i), n_1(j), n_2(j))`$, with Miller–Madow bias correction | `two_sided_screen_full()` (`I_nonbridge_MM`) (Parts III–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Klein $`V_4`$-Closed `496 + 3600` Screen Envelope** ($`\Pi_{\mathrm{env}}`$) **& `3600-D %`** | Minimal $`V_4`$-commuting orthogonal screen projector (rank 496) and strictly closed complement (rank 3,600); inside $`W_{-+}`$ (1,024 D), unbiased complement share `3600-D %` has exact isotropic ceiling $`894/1024 = 447/512 \approx 87.30`$% (`THM-L8b`) | `pi_env_project()`, `pure_nonenv_arrow_share_unb` (`euch_nonenv_3600_unb`) (Parts IV–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **64-Palindrome Chiral Blindness &** $`1/32`$ **Quantum** | The 64 RC-palindromic 6-mers $`(u, \rho(u))`$ vanish identically in $`W_{+-}`$ and $`W_{--}`$ and span 32 D in $`W_{-+}`$, giving exact isotropic share $`32/1024 = 1/32 = 3.125`$% (`THM-V20`, `THM-L8c`) | `pal_Wmp_share`, `p_pal_6bp`, `compute_metazoan_invariants_L5d_L8bc()` (Parts V–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Exact Markov-1 / Markov-2 Nulls & Beyond-$`M_2`$ Geometry** | Closed-form stationary $`64 \times 64`$ tables $`P_{M_1}, P_{M_2}`$ with $`I_{\mathrm{nonbr}} \equiv 0`$; residual $`W_{-+}^{\perp M_2} = W_{-+}(P_{\mathrm{obs}}) - W_{-+}(P_{M_2})`$ compared across species via Frobenius cosine `cos_Beyond-M2` | `exact_markov1_from_dinuc_counts()`, `exact_markov2_from_trinuc_counts()`, `cos_beyond_M2_euch_matrix` (Parts V–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Mammalian** $`M_2`$ **Overshoot Inversion (`THM-L8e`)** | Exact radial-angular identity explaining why $`E_{M_2} > E_{M_1}`$ (and even $`> 100`$%) occurs when $`\lVert W_{-+}^{(M_2)} \rVert_F`$ overshoots $`\lVert W_{-+}^{\mathrm{obs}} \rVert_F \cos\theta_2`$; separates mammals from all 11 non-mammal vertebrates ($`r_{\mathrm{rb}} = +1.000`$) | `thmL8e_mammalian_m2_overshoot` (`longevity-codon-torus`) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Multi-Lag Memory Spectrum &** $`R_{\mathrm{mem}}(30/3)`$ | Lag-resolved non-bridge memory $`I_{\mathrm{nonbr}}^{\mathrm{MM}}(d)`$ across $`d \in \lbrace 3, 6, 9, 10, 15, 30, 90 \rbrace`$ bp (plus $`d = 171`$ bp internal Alu spacing in T2T) and persistence ratio $`I_{\mathrm{nonbr}}(30) / I_{\mathrm{nonbr}}(3)`$ | `DEEP_MEM_LAGS`, `mem_persist_30_over_3` (Parts III, IV, VI) | `EMPIRICAL_TEST` |
| **Split-Half Reliability (`SplitHalf cos(M2)`)** | Alignment-free Beyond-$`M_2`$ cosine between the left and right physical halves of the largest audited chromosome/scaffold (or WGS pool), verifying intra-chromosomal stationarity | `split_half` (`cos_beyond_M2_L_vs_R`) (`longevity-codon-torus`) | `EMPIRICAL_TEST` |
| **Kittler–Illingworth BIC Partitioning (`THM-D7`)** | Parameter-free heteroscedastic 2-component Gaussian BIC threshold on $`\log_{10}(I_{\mathrm{nonbr}}^{\mathrm{raw}})`$ with half-entropy guard ($`H_3 < 3.0`$ bits) and entropy inversion ($`\Delta\mathrm{BIC} > 10`$), separating euchromatin from tandem satellites | `partition_euch_sat_parameter_free()` (Parts IV, VI) | `EMPIRICAL_TEST` |
| **WLS Jackknife Hurst (`H(W_-+)`) & Amniote Bifurcation (`THM-L5d`)** | Megabase-scale weighted least-squares Hurst exponent with Delete-1 Block Jackknife 95% Student-$`t`$ CI; cleanly separates full-chr amniotes (med `0.850`) from non-amniotes (med `0.602`) | `thm_D8_multiscale_hurst_audit()`, `thmL5d_amniote_hurst_bifurcation` (Parts IV, VI) | `EMPIRICAL_TEST` |
| **WW–SS Nucleosome Antiphase & LRV-PELT** | Hann-tapered, quadratic+3-bp OLS pre-whitened FFT of WW vs. SS dinucleotides ($`\approx 180^\circ`$ antiphase near 10.0–10.5 bp); LRV-inflated exact delayed-pruning $`L_2`$ segmentation (`MBIC`) | `exact_ww_autocorr_fft()`, `exact_pelt_l2()` (Parts IV, VI) | `EMPIRICAL_TEST` |
| **COSMIC Jacobians, De Novo Split & Degree-6 Kataegis Polynomial** | Exact $`O(L)`$ probability-normalized linear response $`J_S / N = J_{\mathrm{dn}} + J_{\mathrm{sub}}`$ across 7 COSMIC rate tables (`SBS1`, `SBS2`, `SBS13`, `SBS7a`, `SBS4`), plus all-orders finite-dose expectation $`\mathbb{E}_\varepsilon[B] = \sum_{m=0}^6 \varepsilon^m C_m`$ and double-hit Hessian $`H_{--}`$ | `exact_signature_jacobian()`, `analyze_mutagenesis_signatures()`, `exact_finite_dose_polynomial_v12()` (Parts V–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Universal `705/256` Synonymous Duplex Barrier (`THM-V15`)** | Exact single-base wobble disruption quantum $`\lVert \Delta B_{-+}^{(3600)} \rVert_F^2 = 705/256 \approx 2.7539 \ \mathrm{count}^2`$ plus antisense (`-0`) stop-codon flip coupling | `audit_synonymous_duplex_barrier_v8()` (Parts V–VI) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Sauropsid Silence Law & Archelosaurian Stasis (`THM-L7` / `THM-L8d`)** | Strict monotonic ordering across 8 Sauropsids (`euch_nonenv_3600_unb`: $`\rho_S = -1.000`$; `cos_obs_vs_M2`: $`\rho_S = +1.000`$) and ultra-slow Beyond-$`M_2`$ drift across Testudines & Alligator | `thmL8d_sauropsid_cosM2_law`, `EVOL_CLOCK_PAIRS` (`longevity-codon-torus`) | `EMPIRICAL_TEST` |
| **Toric Evolutionary Slowdown Clock (`Drift / 100 Myr`)** | Beyond-$`M_2`$ toric drift rate $`(1 - \cos_{\mathrm{Beyond}\text{-}M_2}) / (T_{\mathrm{div}} / 100\text{ Myr})`$ across 17 TimeTree-dated species pairs | `EVOL_CLOCK_PAIRS`, `evolutionary_clock_L8` (`longevity-codon-torus`) | `EMPIRICAL_TEST` |
| **FWL Partial Spearman (`FWL(GC)`, `FWL(GC+Len)`)** | Exact Zero-RNG Frisch–Waugh–Lovell orthogonal residualization removing GC% and sequence-length covariates before rank correlation | `exact_ols_gc_resid_spearman()`, `exact_fwl_partial_spearman_multi()` (`longevity-codon-torus`) | `EXACT_MATH` / `EMPIRICAL_TEST` |
| **Cnidarian Compositional Mirage (`THM-L8f`)** | Collapse of `Immortal_Jellyfish × Hydra_Immortal` similarity from raw $`W_{-+}`$ cosine `+0.797` to Beyond-$`M_2`$ cosine `+0.342` ($`\Delta = -0.456`$), proving shared AT-richness rather than shared higher-order immortality syntax | `thmL8f_cnidarian_mirage` (`longevity-codon-torus`) | `NULL_RESULT` |
| **Genomic "OS" Kernel / Splicing / Mutability Rank / Max-CAI / Trojans / HGT** | Species-specific coding $`64 \times 64`$ Markov kernel, splice-junction phase log-likelihood gain, 61-sense-codon local rank, Max-CAI entropy/syntax crash, host-compatible viral genes, and foreign-kernel HGT outliers | `super_codon_proof_v14_8.py` (`rcp()`, `analyze_splice_junctions()`, `markov_mutability_rank_61`, `build_max_cai_sequence()`, Modules A–B) (`codon-torus-syntax`) | `EMPIRICAL_TEST` |

---

## 2. Exact Mathematical Foundations

### 2.1. Discrete Alphabet, Codon Torus & Exact Genetic Codes

- **Nucleotide alphabet:** $`\mathcal{B} = \lbrace \mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T} \rbrace`$ indexed by $`\lbrace 0, 1, 2, 3 \rbrace`$ (`NT_LUT`, with `255` reserved for `N`/contig barriers so zero $`k`$-mer pairs ever cross gaps or contig boundaries).
- **Triplet / codon state space:** $`\mathcal{C} = \mathcal{B}^3 \cong (\mathbb{Z}/4\mathbb{Z})^3 = T_4^3`$, with cardinality $`N_C = 64`$. Each triplet $`c \in \lbrace 0, \dots, 63 \rbrace`$ has base coordinates $`(n_1(c), n_2(c), n_3(c)) \in \lbrace 0, 1, 2, 3 \rbrace^3`$ via $`c = 16 n_1 + 4 n_2 + n_3`$.
- **Watson–Crick reverse-complement involution:** $`\rho(n_1, n_2, n_3) = (3 - n_3, 3 - n_2, 3 - n_1)`$ (`MIRROR`). Since length 3 is odd, $`\rho^2 = \mathrm{id}`$ and $`\rho(c) \ne c`$ for all $`c \in \mathcal{C}`$, partitioning $`\mathcal{C}`$ into exactly 32 unordered mirror pairs.
- **Amino-acid channel map (coding Parts I–III & Track A):** $`\mathcal{A}`$ with $`N_A = 21`$ states (20 canonical amino acids plus stop `*`). The translation map $`\tau: \mathcal{C} \to \mathcal{A}`$ is loaded dynamically from NCBI `transl_table` annotations across 8 verified tables $`\lbrace 1, 2, 3, 4, 5, 6, 11, 12 \rbrace`$ (`set_genetic_code()`), of which 5 appear in the audited 54–100 RefSeq corpus. The sense-codon count $`N_{\mathrm{sense}} = \lvert \lbrace c \in \mathcal{C} : \tau(c) \ne \ast \rbrace \rvert`$ is code-specific ($`61`$ for tables $`1, 11, 12`$; $`60`$ for table $`2`$; $`62`$ for tables $`3, 4, 5`$; $`63`$ for table $`6`$).
- **Paralog-family holdout protocol (Parts I–III):** Isoforms sharing `gene` / `locus_tag` / `protein_id` collapse to the longest valid CDS (*one gene = one vote*), terminal start/stop codons are trimmed, and 80/20 train/test splits are grouped by paralog family (`family_root()`) to prevent homology leakage.

### 2.2. Empirical Conditional Transition Kernel (Coding Parts I–III)

Given a training corpus of coding sequences with codon-bigram count matrix $`B \in \mathbb{Z}_{\ge 0}^{64 \times 64}`$ counting adjacent in-frame transitions $`(c_t = i, c_{t+1} = j)`$, the smoothed 1st-order Markov transition matrix (`rcp()`) is:

```math
P_{\mathrm{emp}}(j \mid i) = \frac{B_{ij} + \alpha}{\sum_{k=0}^{63} B_{ik} + 64\alpha}, \qquad \alpha = 0.1
```

The held-out per-transition empirical log-likelihood (**nats per codon transition**) on a disjoint test set with bigram matrix $`B^{\mathrm{test}}`$ and total transitions $`N_{\mathrm{trans}} = \sum_{i,j} B^{\mathrm{test}}_{ij}`$ is:

```math
\ell_{\mathrm{emp}} = \frac{1}{N_{\mathrm{trans}}} \sum_{i=0}^{63} \sum_{j=0}^{63} B^{\mathrm{test}}_{ij} \ln P_{\mathrm{emp}}(j \mid i)
```

### 2.3. Exact Klein Four-Group ($`V_4 = \lbrace I, T, R, S \rbrace`$) Spectral Decomposition & U-Statistic Debiasing

DNA is a double-stranded, antiparallel, directed polymer. Let $`B \in \mathbb{Z}_{\ge 0}^{64 \times 64}`$ be the empirical triplet-pair count matrix at physical lag $`d`$ bp ($`d = 3`$ bp for adjacent triplets; $`N = \sum_{u,v} B_{uv}`$), $`M = B / N`$ its empirical joint probability matrix, and $`P_\rho \in \lbrace 0, 1 \rbrace^{64 \times 64}`$ the symmetric involutory permutation matrix of $`\rho(c) = \mathrm{rc}(c)`$ ($`(P_\rho)_{uv} = \delta_{u, \rho(v)}`$, $`P_\rho^T = P_\rho`$, $`P_\rho^2 = I`$).

Matching the exact operator names in `klein_v4_pr2_audit()` (Parts III–VI), two commuting orthogonal involutions act linearly on $`\mathbb{R}^{64 \times 64}`$:

1. **Sequence Reversal / Transpose** $`T`$ (`TP = M.T`): reverses triplet-pair reading order $`(u, v) \mapsto (v, u)`$ without reversing intra-triplet base order, i.e., $`T(M) = M^T`$.
2. **Antiparallel Duplex Reverse-Complement** $`R`$ (`RP = M.T[np.ix_(MIRROR, MIRROR)]`): maps a strand's triplet pair $`(u, v)`$ to its complementary-strand antiparallel partner $`(\rho(v), \rho(u))`$ (Chargaff PR2 symmetry), i.e., $`R(M) = P_\rho M^T P_\rho`$, so $`(R M)_{uv} = M_{\rho(v), \rho(u)}`$.
3. **Order-Preserving Mirror Swap** $`S = TR = RT`$ (`SP = M[np.ix_(MIRROR, MIRROR)]`): acts as $`S(M) = P_\rho M P_\rho`$, sending $`(u, v) \mapsto (\rho(u), \rho(v))`$ without swapping pair order.

Together with the identity $`I`$, these four commuting Frobenius isometries form the **Klein Four-Group**:

```math
V_4 = \lbrace I, T, R, S \rbrace \cong \mathbb{Z}/2\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}, \qquad T^2 = R^2 = S^2 = I, \qquad TR = RT = S
```

Its character traces on $`\mathbb{R}^{64 \times 64}`$ are exact integers: $`\mathrm{Tr}(I) = 4096`$, $`\mathrm{Tr}(T) = 64`$ (homodimers $`u = v`$), $`\mathrm{Tr}(R) = 64`$ (the 64 RC-palindromic 6-mers $`v = \rho(u)`$), and $`\mathrm{Tr}(S) = 0`$ (since $`\rho`$ has no fixed points). Every matrix $`M \in \mathbb{R}^{64 \times 64}`$ therefore decomposes uniquely and orthogonally into four exact eigenspaces:

```math
W_{\sigma_T, \sigma_R} = \frac{1}{4}\left(M + \sigma_T T(M) + \sigma_R R(M) + \sigma_T\sigma_R S(M)\right), \qquad \sigma_T, \sigma_R \in \lbrace +1, -1 \rbrace
```

```math
M = W_{++} \oplus W_{+-} \oplus W_{-+} \oplus W_{--}, \qquad \lVert M \rVert_F^2 = \lVert W_{++} \rVert_F^2 + \lVert W_{+-} \rVert_F^2 + \lVert W_{-+} \rVert_F^2 + \lVert W_{--} \rVert_F^2
```

| Klein Sector | $`T`$ (Transpose) | $`R`$ (Duplex PR2) | $`S = TR`$ | Exact Dim | Exact Biological Meaning in Genomics |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $`W_{++}`$ | $`+1`$ | $`+1`$ | $`+1`$ | **1,056** | **Static PR2-Symmetric Form:** reversible background obeying both Chargaff 2nd parity (PR2) and pair-reversal symmetry |
| $`W_{+-}`$ | $`+1`$ | $`-1`$ | $`-1`$ | **1,024** | **Static Strand / PR2 Defect:** reversible strand compositional asymmetry (e.g., GC/AT skew) |
| $`W_{-+}`$ | $`-1`$ | $`+1`$ | $`-1`$ | **1,024** | **PR2-Compliant Directed Time Arrow:** $`5' \to 3'`$ sequential irreversibility preserved across both antiparallel strands (identically zero under within-sector shuffle null $`E_{\mathrm{het}}`$) |
| $`W_{--}`$ | $`-1`$ | $`-1`$ | $`+1`$ | **992** | **Chiral PR2-Breaking Directed Flow:** simultaneously time-irreversible and strand-asymmetric (injected by strand-coordinated mutagenesis such as APOBEC3 kataegis or unidirectional viral integration) |

**Exact U-Statistic Debiasing (Eliminating $`O(1/N)`$ Length Bias across Genes & Chromosomes):**
Because raw squared norms $`\lVert W_\varepsilon \rVert_F^2`$ carry positive $`O(1/N)`$ multinomial noise, Parts IV–VI compute exact unbiased U-statistic energies (`norm2_W_*_unb`) using $`p_{\mathrm{diag}} = \mathrm{Tr}(M)`$ and $`p_{\mathrm{pal}} = \sum_{u=0}^{63} M_{u, \rho(u)}`$:

```math
f_I = \frac{N \lVert M \rVert_F^2 - 1}{N - 1}, \quad f_T = \frac{N \langle M, T(M) \rangle_F - p_{\mathrm{diag}}}{N - 1}, \quad f_R = \frac{N \langle M, R(M) \rangle_F - p_{\mathrm{pal}}}{N - 1}, \quad f_S = \frac{N \langle M, S(M) \rangle_F}{N - 1}
```

```math
u_{\sigma_T, \sigma_R} = \frac{1}{4}\left(f_I + \sigma_T f_T + \sigma_R f_R + \sigma_T\sigma_R f_S\right), \qquad \mathrm{PR2\text{-}ok}_{\mathrm{unb}} = \frac{\max(u_{-+}, 0)}{\max(u_{-+}, 0) + \max(u_{--}, 0)}
```

Under $`H_0 : P \in W_{++}`$, exact degenerate U-statistic null variances (`klein_energy_sd_from_null()`) are $`\mathrm{Var}(u_{+-}) = (p_2 + d_2 - l_2)/(2N(N-1))`$, $`\mathrm{Var}(u_{-+}) = (p_2 - d_2 + l_2)/(2N(N-1))`$, and $`\mathrm{Var}(u_{--}) = (p_2 - d_2 - l_2)/(2N(N-1))`$, where $`p_2 = \lVert P_{++} \rVert_F^2`$, $`d_2 = \sum_u (P_{++})_{uu}^2`$, and $`l_2 = \sum_u (P_{++})_{u,\rho(u)}^2`$.

---

## 3. Geometric Form vs. Informational Program Metrics

### 3.1. The 32 Mirror Pairs & Mirror $`L_1`$ Asymmetry (`mirror_l1_asymmetry`)

Let $`f(c) = \frac{1}{N}\sum_{t=1}^{N} \mathbf{1}[c_t = c]`$ be the empirical codon frequency in a sequence. The **Mirror $`L_1`$ Asymmetry** is the total variation distance between $`f`$ and $`f \circ \rho`$ (codon-level PR2 deviation):

```math
A_{\mathrm{mirror}} = \frac{1}{2} \sum_{c=0}^{63} \left\lvert f(c) - f(\rho(c)) \right\rvert = \sum_{k=1}^{32} \left\lvert f(c_k) - f(\rho(c_k)) \right\rvert \in [0, 1]
```

- $`A_{\mathrm{mirror}} = 0`$ indicates exact trinucleotide PR2 balance (typical of long intronic/intergenic DNA).
- Elevated $`A_{\mathrm{mirror}} > 0`$ measures strand symmetry breaking driven by protein-coding selection and transcription-coupled repair in mature exons.

### 3.2. Entropies, Markov Flow Asymmetry & Composition

- **64-Codon Shannon Entropy (`codon_entropy_bits` / `H_3mer_bits`):**

  ```math
  H_{64} = -\sum_{c : f(c) > 0} f(c)\log_2 f(c) \in [0, 6] \text{ bits}
  ```

- **32-Mirror-Pair Entropy (`mirror_pair_entropy_bits`):** Let $`p_k = f(c_k) + f(\rho(c_k))`$ for each unordered mirror pair $`k \in \lbrace 1, \dots, 32 \rbrace`$:

  ```math
  H_{32} = -\sum_{k : p_k > 0} p_k\log_2 p_k \in [0, 5] \text{ bits}
  ```

- **Markov Flow Asymmetry (`flow_asymmetry_frob`):** For any non-zero non-negative count matrix $`B \in \mathbb{Z}_{\ge 0}^{64 \times 64}`$ (where $`B_{ij} B_{ji} \ge 0`$ guarantees the $`\sqrt{2}`$ upper bound), measures total $`5' \to 3'`$ transition-reversal breaking and links directly to the $`T = -1`$ odd $`V_4`$ energy fractions $`E_{-+}, E_{--}`$ (where $`E_{\sigma_T, \sigma_R} = \lVert W_{\sigma_T, \sigma_R} \rVert_F^2 / \lVert M \rVert_F^2`$):

  ```math
  \mathcal{F}_{\mathrm{asym}} = \frac{\lVert B - B^T \rVert_F}{\lVert B \rVert_F} = 2\sqrt{E_{-+} + E_{--}} \in [0, \sqrt{2}]
  ```

- **Stop Density (`stop_density_per_100`):** Stop triplets per 100 codons ($`\approx 0`$ in true internal coding exons; $`3/64 \times 100 \approx 4.69`$ per 100 in uniform random DNA under the standard genetic code).
- **GC and GC3 ($`\mathrm{GC}`$, $`\mathrm{GC}_3`$):** Total G+C nucleotide fraction and 3rd-codon-position G+C fraction.

---

## 4. Conditional Syntax Stack ($`H_0`$–$`H_7`$), $`496 \oplus 3600`$ Screen Envelope & Beyond-$`M_2`$ Geometry

Every analytical syntax residual $`\Delta_k = \ell_{\mathrm{emp}} - \ell_{H_k}`$ (in nats per codon transition) measures the out-of-sample predictive gain of the empirical $`64 \times 64`$ codon-pair Markov model over null baseline $`H_k`$.

> **Zero-RNG vs. Seeded-Cross-Validation Boundary:** All primary proof and statistical pipelines in **Parts II–VI** (`codon_torus_real_audit_v3_bnt162b2.py`, `codon_memory_spectrum_v3.py`, `human_t2t_atlas_v2_9_1.py`, `tortoise_longevity_torus_v1_0.py`) and the entire **Analytical Null Tower ($`H_0`$–$`H_{3b}`$, $`M_1`$, $`M_2`$, $`16 \times 16`$ Screen, $`\Pi_{\mathrm{env}}`$, Beyond-$`M_2`$, Klein $`V_4`$)** are **100% Zero-RNG** (verified via static AST audit in CI for `longevity-codon-torus`, with only an optional `--mc-check` Monte Carlo cross-validation utility in `codon_memory_spectrum_v3.py`). In **Part I** (`super_codon_proof_v14_8.py`), optional permutation controls ($`H_4`$–$`H_7`$) and gene-level 95% bootstrap CIs use fixed-seed deterministic PRNG solely as secondary cross-validation (and Part III replaces $`H_4`$–$`H_7`$ with exact closed-form Zero-RNG analytical expectations).

### 4.1. Exact Analytical Null Tower ($`H_0`$–$`H_{3b}`$, Strictly Zero-RNG)

| Null ID | Metric Symbol | Exact Factorized Baseline $`P_{H_k}(j \mid i)`$ | Confounder Eliminated |
| :--- | :--- | :--- | :--- |
| $`H_0`$ | $`\Delta_0`$ (`d0`) | $`P_{\mathrm{marg}}(j)`$ (i.i.d. codon frequencies) | Global codon usage bias (CUB), GC, and $`\mathrm{GC}_3`$ composition |
| $`H_1`$ | $`\Delta_1`$ (`d1`) | $`P(j \mid n_3(i))`$ (conditioned on last base of codon $`i`$) | Inter-codon boundary dinucleotide effects (e.g., $`\mathrm{C}_3\text{--}\mathrm{G}_1`$ CpG depletion) |
| $`H_2`$ | $`\Delta_2`$ (`d2`) | $`P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P(j \mid \tau(j))`$ | Amino-acid dipeptide bias + independent synonymous choice |
| $`H_{2b}`$ | $`\Delta_{2b}`$ (`d2b`) | $`P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P_{\mathrm{emp}}(j \mid i, \tau(j))`$ *(see chain-rule note below)* | AA dipeptide bias + conditional synonymous codon-pair coupling $`P_{\mathrm{emp}}(j \mid i, \tau(j))`$, isolating **codon-$`i \to`$ next-AA $`\tau(j)`$ coupling** $`\ln \frac{P_{\mathrm{emp}}(\tau(j) \mid i)}{P_{\mathrm{AA}}(\tau(j) \mid \tau(i))}`$ (in-sample / asymptotically equal to $`I(c_t ; \tau(c_{t+1}) \mid \tau(c_t))`$, sense $`\mathrm{df} = 779`$) |
| $`H_3`$ | $`\Delta_3`$ (`d3`) | $`P_{\mathrm{nt}}(n_1(j) \mid n_3(i)) \cdot P_{\mathrm{nt}}(n_2(j) \mid n_1(j)) \cdot P_{\mathrm{nt}}(n_3(j) \mid n_2(j))`$ | Folded 1st-order dinucleotide Markov background ($`M_1`$) |
| $`H_{3b}`$ | $`\Delta_{3b}`$ (`d3b`) | $`P_{\mathrm{tri}}(n_1(j) \mid n_2(i), n_3(i)) \cdot P_{\mathrm{tri}}(n_2(j) \mid n_3(i), n_1(j)) \cdot P_{\mathrm{tri}}(n_3(j) \mid n_1(j), n_2(j))`$ | Folded 2nd-order nucleotide trigram ($`M_2`$) DNA context (strictest local composition control) |

**Exact Chain-Rule Decomposition of $`\Delta_2`$ (Preventing $`H_{2b}`$ vs. $`H_5`$ Confusion):**
By the chain rule, $`P_{\mathrm{emp}}(j \mid i) = P_{\mathrm{emp}}(\tau(j) \mid i) \cdot P_{\mathrm{emp}}(j \mid i, \tau(j))`$, partitioning $`\Delta_2 = \ell_{\mathrm{emp}} - \ell_{H_2}`$ orthogonally:

```math
\underbrace{\ln \frac{P_{\mathrm{emp}}(j \mid i)}{P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P(j \mid \tau(j))}}_{\Delta_2} = \underbrace{\ln \frac{P_{\mathrm{emp}}(\tau(j) \mid i)}{P_{\mathrm{AA}}(\tau(j) \mid \tau(i))}}_{\text{Codon } i \to \text{next AA } \tau(j)} + \underbrace{\ln \frac{P_{\mathrm{emp}}(j \mid i, \tau(j))}{P(j \mid \tau(j))}}_{\text{Pure synonymous codon-pair coupling}}
```

- Subtracting $`H_{2b}`$ ($`P_{\mathrm{AA}}(\tau(j) \mid \tau(i)) \cdot P_{\mathrm{emp}}(j \mid i, \tau(j))`$, the exact $`H_5`$ conditional synonymous kernel) from $`P_{\mathrm{emp}}`$ yields $`\Delta_{2b}`$ (first term: codon $`i \to`$ next AA $`\tau(j)`$), whereas $`\ell_{H_{2b}} - \ell_{H_2} = \Delta_2 - \Delta_{2b}`$ isolates the second term (pure synonymous codon-pair coupling).
- **Stop-codon & phase note on $`H_3, H_{3b}`$:** Because trimmed internal CDSs contain 0% stop codons whereas unnormalized nucleotide Markov models assign $`\approx 3\text{--}5`$% mass to stop triplets (up to $`+0.046`$ nats/codon baseline offset), audits of $`\Delta_3, \Delta_{3b}`$ record whether $`P_{\mathrm{nt}}, P_{\mathrm{tri}}`$ are frame-pooled or frame-specific ($`3 \to 1, 1 \to 2, 2 \to 3`$) and whether probabilities are renormalized over the $`N_{\mathrm{sense}}`$ sense codons.

### 4.2. Two-Sided $`16 \times 16`$ Screen, Klein $`V_4`$-Closed `496 + 3600` Envelope & Beyond-$`M_2`$ Geometry

Let $`S(u) = (n_2(u), n_3(u)) \in \lbrace 0, \dots, 15 \rbrace`$ (`SUF16`) be the 2-base suffix of the left triplet $`u`$ and $`O(v) = (n_1(v), n_2(v)) \in \lbrace 0, \dots, 15 \rbrace`$ (`OUT16`) be the 2-base prefix of the right triplet $`v`$ (forming 256 four-base boundary states).

- **Four-Term Screen Split (`two_sided_screen_full()`, `THM-D3`):** Any triplet-pair mutual information splits identically into four non-negative terms:

  ```math
  I(X; Y) = \underbrace{I(S(X); O(Y))}_{I_{\mathrm{bridge}}} + \underbrace{I(X; O(Y) \mid S(X))}_{D_{5'\mathrm{lead}}} + \underbrace{I(S(X); Y \mid O(Y))}_{D_{3'\mathrm{wobble}}} + \underbrace{I(X; Y \mid S(X), O(Y))}_{D_{1\leftrightarrow 3}}
  ```

  The **Non-Bridge Memory** (`I_nonbr_MM`) subtracts the exact Miller–Madow finite-sample bias:

  ```math
  I_{\mathrm{nonbr}}^{\mathrm{MM}} = \left(D_{5'\mathrm{lead}} + D_{3'\mathrm{wobble}} + D_{1\leftrightarrow 3}\right) - \frac{\mathrm{df}_{\mathrm{nonbr}}}{2N}
  ```

  with exact degrees of freedom $`\mathrm{df} = 225 + 720 + 720 + 2304 = 3969 = 63^2`$ on the full 64-triplet torus ($`\mathrm{df}_{\mathrm{nonbr}} = 3744`$), and $`225 + 675 + 675 + 2025 = 3600 = 60^2`$ on the 61-sense-codon coding sub-torus. Under antiparallel duplex reversal $`R`$, $`I_{\mathrm{bridge}}`$ and $`D_{1\leftrightarrow 3}`$ are invariant while $`D_{5'\mathrm{lead}} \leftrightarrow D_{3'\mathrm{wobble}}`$ swap identically.

- **Klein $`V_4`$-Closed `496 + 3600` Screen Envelope (`pi_env_project()`, `THM-D13`, `THM-V16`):** Let $`D_S, D_O`$ be the orthogonal block-averaging projectors onto `SUF16` and `OUT16`, and $`D_{C_2} = D_S D_O`$. The minimal orthogonal projector commuting with **all** of $`V_4 = \lbrace I, T, R, S \rbrace`$ is:

  ```math
  \Pi_{\mathrm{env}}(M) = D_S M D_O + D_O M D_S - D_{C_2} M D_{C_2}
  ```

  Its image has rank **496** ($`132 W_{++} + 118 W_{+-} + 130 W_{-+} + 116 W_{--}`$) and its strictly closed orthogonal complement $`\mathrm{Ker}(\Pi_{\mathrm{env}})`$ has rank **3,600** ($`924 W_{++} + 906 W_{+-} + 894 W_{-+} + 876 W_{--}`$). Inside $`W_{-+}`$ (1,024 D):
  - **`3600-D %`** (`pure_nonenv_arrow_share_unb`) is the U-statistic unbiased share of $`W_{-+}`$ energy in the 3,600-D complement, with exact isotropic relaxation ceiling $`894 / 1024 = 447 / 512 = 87.3046875`$% (**THM-L8b**).
  - The 64 RC-palindromic 6-mers $`(u, \rho(u))`$ vanish in $`W_{+-}`$ and $`W_{--}`$ and span 32 dimensions inside $`W_{-+}`$, defining the exact palindromic isotropy quantum $`32 / 1024 = 1/32 = 3.125`$% (**THM-V20**, **THM-L8c**).

- **Closed-Form Markov-1 & Markov-2 Nulls (`THM-V11`, `THM-V11.2`):** Parts V–VI construct exact stationary $`64 \times 64`$ joint probability tables from 4×4 dinucleotides (`exact_markov1_from_dinuc_counts()`) and 64-trinucleotide counts (`exact_markov2_from_trinuc_counts()`):

  ```math
  P_{M_1}(a_0 a_1 a_2, b_0 b_1 b_2) = p_1(a_0) T(a_1 \mid a_0) T(a_2 \mid a_1) T(b_0 \mid a_2) T(b_1 \mid b_0) T(b_2 \mid b_1)
  ```

  ```math
  P_{M_2}(a_0 a_1 a_2, b_0 b_1 b_2) = p_3(a_0 a_1 a_2) T_2(b_0 \mid a_1 a_2) T_2(b_1 \mid a_2 b_0) T_2(b_2 \mid b_0 b_1)
  ```

  Both satisfy $`I_{\mathrm{nonbridge}}(P_{M_1}) = I_{\mathrm{nonbridge}}(P_{M_2}) \equiv 0`$ identically (verified to $`< 10^{-16}`$ in self-tests 11–12).

- **Beyond-$`M_2`$ Residual, Alignment-Free Cosine & Radial-Angular Identity (`THM-L8e`):** In whole-chromosome euchromatin (Parts V–VI), the Beyond-$`M_2`$ residual vector is the difference of $`W_{-+}`$ joint projections on the full 64-triplet space (no stop-codon exclusion):

  ```math
  W_{-+}^{\perp M_2}(X) = W_{-+}(P_{\mathrm{obs}}^{(X)}) - W_{-+}(P_{M_2}^{(X)}), \qquad \cos_{\mathrm{Beyond}\text{-}M_2}(X, Y) = \frac{\langle W_{-+}^{\perp M_2}(X), W_{-+}^{\perp M_2}(Y) \rangle_F}{\lVert W_{-+}^{\perp M_2}(X) \rVert_F \thinspace \lVert W_{-+}^{\perp M_2}(Y) \rVert_F}
  ```

  Because $`W_{-+}(P_{M_2})`$ is a compositional baseline rather than an orthogonal projection of $`W_{-+}(P_{\mathrm{obs}})`$, the relative residual energy $`E_{M_k}`$ obeys the exact **Radial-Angular Pythagorean Identity** (self-test 62, error $`2.22 \times 10^{-16}`$):

  ```math
  E_{M_k} = \frac{\lVert W_{-+}^{\mathrm{obs}} - W_{-+}^{(M_k)} \rVert_F^2}{\lVert W_{-+}^{\mathrm{obs}} \rVert_F^2} = (1 - \cos^2 \theta_k) + (\kappa_k - \cos \theta_k)^2, \qquad \kappa_k = \frac{\lVert W_{-+}^{(M_k)} \rVert_F}{\lVert W_{-+}^{\mathrm{obs}} \rVert_F}
  ```

  When $`\kappa_2`$ overshoots $`\cos\theta_2`$, `Beyond-M2 %` ($`100 E_{M_2}`$) can exceed `100%` (e.g., `American_Lobster`: `121.8%`) and `Beyond-M2 %` exceeds `Beyond-M1 %` — generating the **Mammalian $`M_2`$ Overshoot Inversion (`THM-L8e`)**, where $`\Delta E = 100(E_{M_2} - E_{M_1})`$ is strictly positive in 5 of 6 mammals and lies in `[-0.35, +18.00]` pp for all 6 mammals (med `+5.81` pp), cleanly separated by a `+5.03` pp zero-overlap gap from all 11 non-mammal vertebrates (`[-14.21, -5.39]` pp, med `-9.70` pp; $`r_{\mathrm{rb}} = +1.000`$, exact DP $`p = 1.62 \times 10^{-4}`$). Across all 17 sampled vertebrates, *C. elegans* forms a near-orthogonal island ($`\cos_{\mathrm{Beyond}\text{-}M_2} \in [-0.147, +0.009]`$).

### 4.3. Surrogate & Permutation Cross-Validation Nulls ($`H_4`$–$`H_7`$)

For every surrogate control $`k \in \lbrace 4, 5, 6, 7 \rbrace`$, the residual uses uniform sign convention $`\Delta H_k = \ell_{\mathrm{real}} - \overline{\ell}_{\mathrm{surr}, k}`$ (seeded-deterministic in Part I; exact closed-form Zero-RNG in Part III):

- $`H_4`$ — **Block-Shuffle Control** ($`\Delta H_4(L)`$): Permutes contiguous blocks of $`L \in \lbrace 3, 10, 29, 30, 100 \rbrace`$ codons within each test gene to test medium-range sequential order.
- $`H_5`$ — **AA-Preserving Generative Surrogate** ($`\Delta H_5`$ & $`\Delta H_{5,\mathrm{transfer}}`$): Fixes the 1st codon and 100% of the encoded amino-acid sequence, generating synthetic synonymous sequences sequentially from $`P_{\mathrm{emp}}(c_{t+1} \mid c_t, \tau(c_{t+1}))`$.
- $`H_6`$ — **Within-Gene Synonymous Shuffle** ($`\Delta H_6`$): Permutes synonymous codons **inside each individual gene**, preserving 100% of the protein sequence **and** 100% of every gene's exact codon counts, $`\mathrm{GC}_3`$, and CAI.
- $`H_7`$ — **Mirror-Pair-Preserving Shuffle** ($`\Delta H_7`$): Inside each gene, shuffles codons only among positions sharing the same unordered mirror pair $`k \in \lbrace 1, \dots, 32 \rbrace`$, preserving static mirror-pair counts while destroying directed order.

---

## 5. Whole-Chromosome T2T Atlas, Splicing, Virome & COSMIC Mutagenesis Definitions

### 5.1. Whole-Chromosome Physics (`human-t2t-torus-atlas` & `longevity-codon-torus`)
- **Kittler–Illingworth BIC Partitioning (`partition_euch_sat_parameter_free()`, `THM-D7`):** Parameter-free euchromatin vs. tandem-satellite partition combining the exact Shannon half-entropy guard ($`H_3 < 3.0`$ bits) with heteroscedastic Kittler–Illingworth (1986) 2-component Gaussian BIC argmax on $`\log_{10}(I_{\mathrm{nonbr}}^{\mathrm{raw}})`$ constrained to the entropy-inversion half-space ($`\Delta\mathrm{BIC} > 10.0`$). On Human T2T-CHM13v2.0 (3.117 Gb), this cleanly isolates the **2.813 Gb non-satellite euchromatic compartment** from tandem centromeric arrays (including 171 bp $`\alpha`$-satellites).
- **Multi-Lag Triplet Arrow ($`d = 3 \dots 171`$ bp):** On Human T2T euchromatin, reveals spaced palindromes (`CCA-TGG`, 6.47% at $`d = 6`$ bp) and the **internal Alu architecture** — the canonical 171 bp spacing between the Alu central linker motif (`CTCTACT`, consensus nt $`\approx 111`$) and its $`3'`$ poly(A) tail (nt $`\approx 282`$), generating 25.36% of the non-satellite arrow at $`d = 171`$ bp *(distinct from the 171 bp $`\alpha`$-satellite monomer already removed by `THM-D7`)*. Across the 30 animal genomes (`DEEP_MEM_LAGS`), tracks memory decay $`I_{\mathrm{nonbr}}^{\mathrm{MM}}(d)`$ and persistence $`R_{\mathrm{mem}}(30/3) = I_{\mathrm{nonbr}}^{\mathrm{MM}}(30) / I_{\mathrm{nonbr}}^{\mathrm{MM}}(3)`$.
- **WLS Jackknife Hurst (`thm_D8_multiscale_hurst_audit()`, `THM-D8`):** Weighted least-squares Hurst exponent $`H_{\mathrm{WLS}}`$ across sector aggregation scales $`m \in \lbrace 1, 2, 4, 8, 16, 32, 64 \rbrace`$ (200-kb base sectors) with Delete-1 Macro-Block Jackknife 95% Student-$`t`$ CIs.
- **WW–SS Nucleosome Antiphase & LRV-PELT (`THM-D12`, `THM-D18`):** Hann-tapered, quadratic + 3-bp OLS pre-whitened FFT autocorrelation of $`\mathrm{WW} = \lbrace \mathrm{AA, AT, TA, TT} \rbrace`$ vs. $`\mathrm{SS} = \lbrace \mathrm{CC, CG, GC, GG} \rbrace`$ ($`\approx 180^\circ`$ antiphase near 10.0–10.5 bp); LRV-calibrated exact delayed-pruning PELT $`L_2`$ segmentation (`exact_pelt_l2()`, MBIC penalty $`\beta = 3 \ln n`$).

### 5.2. Splicing, Mutability & Biotech Recoding (`codon-torus-syntax`)
- **Four-State Intron/Exon Comparison:** Every multi-exon human RefSeqGene (`TP53` `NG_017013.2`, `BRCA1`, `KRAS`, `GAPDH`, etc.) is scored in four states: `final_exons_only`, `full_gene_with_introns_f0`, `full_gene_with_introns_3f` (all 3 reading frames), and `introns_only`.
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

- **Biotech Max-CAI Crash (`build_max_cai_sequence()`):** Deterministic synonymous recoding replacing every codon $`c`$ with $`\arg\max_{c' : \tau(c') = \tau(c)} P_{\mathrm{marg}}(c')`$, preserving 100% of the protein sequence while collapsing $`H_{64}`$ and degrading native conditional syntax ($`\Delta_2, \Delta_{2b}`$).

### 5.3. Virome Immune Evasion & Exact COSMIC Mutagenesis Algebra (`virome-oncogenomics-torus` & `longevity-codon-torus`)
- **ZAP/CpG vs. APOBEC3 Evasion Axes:** Quantifies GC-controlled `CpG O/E` (host ZAP evasion / `SBS1` aging-clock fuel) versus base- and dinucleotide-controlled `TCW O/E` ($`\mathrm{W} \in \lbrace \mathrm{A}, \mathrm{T} \rbrace`$, host APOBEC3 evasion).
- **Exact COSMIC Jacobian & De Novo vs. Substrate Split (`exact_signature_jacobian()`, `THM-V3`, `THM-V3.3`):** Across 7 canonical rate tables (`SBS1_CpG_sym`, `SBS2_APOBEC_plus`, `SBS13_APOBEC_plus`, `SBS2_APOBEC_sym`, `SBS7a_UV_plus`, `SBS4_Tobacco_plus`, `SBS4_Tobacco_sym`), decomposes the exact $`O(L)`$ linear response $`J(s)`$ of $`B`$ into the probability-normalized ($`M = B/N`$) de novo and substrate-coupled components:

  ```math
  J_{\mathrm{dn}}(s) = \frac{1}{2N}\left(J(s) + J(\mathrm{rc}(s))\right), \qquad J_{\mathrm{sub}}(s) = \frac{1}{2N}\left(J(s) - J(\mathrm{rc}(s))\right)
  ```

  For any strand-symmetric process (`SBS1_CpG_sym`), $`\Pi_{--}(J_{\mathrm{dn}}) \equiv 0`$ **identically at first order** (verified $`\chi_{--}^{\mathrm{dn}} \times 10^4 = 10^4 \lVert \Pi_{--}(J_{\mathrm{dn}}) \rVert_F^2 < 3 \times 10^{-34}`$ float64 machine zero across all 30 species; max $`2.60 \times 10^{-34}`$ in `Honeybee`, i.e., $`\lVert \Pi_{--}(J_{\mathrm{dn}}) \rVert_F < 1.62 \times 10^{-19}`$), and the symmetrized all-orders response $`\frac{1}{2}(\mathbb{E}_\varepsilon[B(s)] + \mathbb{E}_\varepsilon[B(\mathrm{rc}(s))])`$ has zero $`W_{--}`$ component at every dose $`\varepsilon \in [0, 1]`$, proving any chiral drift under `SBS1` is 100% substrate-coupled.
- **All-Orders Degree-6 Kataegis Polynomial & Universal `705/256` Barrier (`THM-V12`, `THM-V15`):** Exact independent-site mutagenesis expectation valid for every dose $`\varepsilon \in [0, 1]`$:

  ```math
  \mathbb{E}_\varepsilon[B] = \sum_{m=0}^{6} \varepsilon^m C_m, \qquad C_0 = B_0, \quad C_1 = J_S, \quad 2C_2 = H_S
  ```

  where $`H_{--} = \Pi_{--}(H_S / N)`$ is the probability-normalized double-hit kataegis Hessian curvature. Every generic interior single-base synonymous wobble substitution obeys the exact 3,600-D disruption quantum $`\lVert \Delta B_{-+}^{(3600)} \rVert_F^2 = 705/256 \approx 2.7539 \ \mathrm{count}^2`$ (self-test 18, error `0.0`).

---

## 6. Direct Response to Peer-Review Questions: Longevity Mechanisms, Audited Results vs. `NULL_RESULT`, & Mandatory Controls

This section directly addresses **how toric genomic patterns could relate to longevity and biophysical stability** (Kevin McKernan's Question #2 & Dr. Jack Kruse's biophysical inquiry), **which signals ALREADY survive strict controls vs. which are logged as `NULL_RESULT`** (Kevin McKernan's Question #3), and **visual comparative auditability** (Christophe Chauprade's Aldabra giant tortoise benchmark).

### 6.1. Strict Epistemic Boundary: What Is Measured vs. What Is Hypothesized
- **What is ALREADY established (`EMPIRICAL_TEST`, 64/64 Zero-RNG CI green in `v1.5.0`):** Deterministic, zero-RNG measurements across **30 animal genomes (`EXTREMES30_PANEL`: 17 mortal vertebrates + 13 invertebrates)** — including **Aldabra giant tortoise** (*Aldabrachelys gigantea*, `CM047479.1`, 190 yr), **Galápagos giant tortoise** (*Chelonoidis abingdonii*, `NC_133769.1`, 175 yr), **Ocean quahog** (*Arctica islandica*, `CM192519.1`, 507 yr), **Greenland shark** (*Somniosus microcephalus*, `NC_140987.1`, 400 yr), **Rougheye rockfish** (*Sebastes aleutianus*, `CAKAKS010000074.1`, 205 yr), **Human T2T** (`NC_060925.1`, 122.5 yr), **Blue whale** (*Balaenoptera musculus*, `NC_045785.1`, 110 yr), **American lobster** (`NW_024713129.1`, 100 yr), **American alligator** (`NC_081824.1`, 75 yr), **African elephant** (`NC_087342.1`, 70 yr), **Naked mole-rat** (`NW_028258377.1`, 37 yr), **Greater mouse-eared bat** (*Myotis myotis*, `CM138244.1`, 37 yr), **Hydra** (`NC_088931.1`, $`\infty`$), **Immortal jellyfish** (*Turritopsis dohrnii*, `GCA_025167195.1`, $`\infty`$), down to **Turquoise killifish** (0.6 yr), **Fruit fly** (0.25 yr), and ***C. elegans*** (0.06 yr) — plus 30 Jonathan longevity/cancer/DNA-repair orthologs (`JONATHAN_LONGEVITY_GENES`).
- **What is NOT claimed as proven causality (`OPEN_CONJECTURE`):** Cross-species correlation between a toric genomic metric and maximum lifespan ($`T_{\max}`$) does **not** by itself prove that the pattern *causes* longevity. Crucially, our own global BH-FDR ledger **falsifies** the naive hypothesis of a single universal vertebrate longevity scalar (`NULL_RESULT` below).

### 6.2. Three Testable Biophysical Mechanisms & Clade-Specific Strategies
1. **Somatic Mutation Buffering & DNA Repair Fidelity:** Tightly constrained local repeat-memory texture (low $`I_{\mathrm{nonbr}}^{\mathrm{MM}}`$), high Markov-2 fidelity (`cos_obs_vs_M2`), and ultra-slow Beyond-$`M_2`$ drift per 100 Myr (**Archelosaurian Stasis**) may either directly reduce replication-slippage / double-strand-break vulnerability *or* act as an evolutionary readout ("fossil record") of superior DNA-repair fidelity and low replication-error rates. *Direct external falsification test:* regress species-level toric indices against empirically measured cross-species **somatic mutation rates per year** (Cagan et al., *Nature* 2022) and contrast CDS vs. intronic/intergenic compartments within each genome.
2. **Suppression of Aging-Clock (`SBS1`) & Kataegis (`SBS2`/`SBS13`) Substrates:** Quantified directly by GC-controlled `CpG O/E`, `TCW O/E`, de novo chiral susceptibility $`\chi_{--}^{\mathrm{dn}}`$, and double-hit Hessian curvature $`\lVert H_{--} \rVert_F^2`$ across cancer-resistance and DNA-repair orthologs (`TP53`, `BRCA1`, `BRCA2`, `XRCC3`, `XRCC5`, `HAS2`, `POT1`, `PIK3CA`).
3. **Translational Cadence, Proteostasis & Antisense Stop Barriers:** Synonymous codon-pair syntax ($`\Delta H_6`$, universal `705/256` barrier, and antisense `-0` stop-codon flip coupling) constrains ribosome kinetics and suppresses out-of-frame/antisense translation products over multi-decade lifespans.

**Why Multiple Evolutionary Strategies Exist:** Long-lived clades do not converge on one scalar trick — our 30-species atlas reveals distinct regimes (slow-clock Archelosaurian stasis vs. repeat-rich Greenland shark vs. mammalian Alu/palindromic depletion vs. unmethylated invertebrate/regenerative architectures).

### 6.3. Audited Results Ledger: What Survived (`EMPIRICAL_TEST`) vs. What Failed (`NULL_RESULT`) in `v1.5.0`

All statistics below are reproduced verbatim from `results_tortoise_v1_5/extremes_immortals_audit.json` and `deep_toric_physics_L8.json` (Zero-RNG: exact DP Mann–Whitney $`U`$; exact $`2/n!`$ permutation for $`\lvert \rho_S \rvert = 1`$ and deterministic Student-$`t`$ $`p`$-values for $`\lvert \rho_S \rvert < 1`$; BH-FDR):

| Finding / Control Test | Observed Effect & Deterministic $`p`$ / $`q_{\mathrm{BH}}`$ | Epistemic Status |
| :--- | :--- | :---: |
| **Sauropsid Silence Law (`THM-L7` / `THM-L8d`, `n = 8` Sauropsids)** | `euch_nonenv_3600_unb`: $`\rho_S = -1.000`$ ($`p = 4.96 \times 10^{-5}, q_{\mathrm{BH}} = 0.0016`$); `cos_obs_vs_M2`: $`\rho_S = +1.000`$ ($`p = 4.96 \times 10^{-5}`$); `tcw_oe_euch`: $`\rho_S = +0.905`$ ($`q_{\mathrm{BH}} = 0.0321`$); `euch_I_nonbr_MM`: $`\rho_S = -0.881`$ ($`q_{\mathrm{BH}} = 0.0411`$) | `EMPIRICAL_TEST` |
| **17-Pair Toric Evolutionary Slowdown Clock (`THM-L8`)** | Testudinoidea = `0.0075` (`Aldabra × Galápagos`), `0.0135` (`Aldabra × Desert`), `0.0238` (`Aldabra × Painted`) (deep Cryptodira `Aldabra × Softshell`, 160 Myr = `0.1180`); Archelosauria (`Aldabra × Alligator`, 255 Myr) = `0.0431` vs. inter-order Placentalia (`Human × Whale/Mouse/Bat/Elephant`) = `0.326–0.450` (Rodentia `Mole-Rat × Mouse` = `0.213`) and Culicidae = `0.488` per 100 Myr | `EMPIRICAL_TEST` |
| **Amniote Hurst Bifurcation (`THM-L5d`)** | Full-chr amniotes ($`> 100`$ Mb, $`n_1 = 13`$, med `0.850`) vs. non-amniotes ($`n_2 = 14`$, med `0.602`): $`r_{\mathrm{rb}} = +0.857`$, exact DP $`p = 3.72 \times 10^{-5}`$ | `EMPIRICAL_TEST` |
| **Mammalian Palindromic Depletion (`THM-L8c`)** | Mammals ($`n_1 = 6`$, med `2.05%`) vs. non-mammals ($`n_2 = 24`$, med `3.40%`): $`r_{\mathrm{rb}} = -0.778`$, exact DP $`p = 2.14 \times 10^{-3}`$; all 5 Testudines sit in `3.05–3.15%` on the exact `1/32 = 3.125%` quantum | `EMPIRICAL_TEST` |
| **Mammalian $`M_2`$ Overshoot Inversion (`THM-L8e`)** | Mammals ($`n_1 = 6`$, `[-0.35, +18.00]` pp, med `+5.81` pp) vs. non-mammal vertebrates ($`n_2 = 11`$, `[-14.21, -5.39]` pp, med `-9.70` pp; `+5.03` pp gap): $`r_{\mathrm{rb}} = +1.000`$, exact DP $`p = 1.62 \times 10^{-4}`$ | `EMPIRICAL_TEST` |
| **COSMIC Clade Bifurcations (`THM-L5e`)** | Amniotes vs. non-amniotes `SBS7a` UV ($`r_{\mathrm{rb}} = +0.920`$, DP $`p = 1.33 \times 10^{-6}`$); Mammals vs. Sauropsids `SBS2` & `TCW O/E` ($`r_{\mathrm{rb}} = +1.000`$, DP $`p = 6.66 \times 10^{-4}`$) | `EMPIRICAL_TEST` |
| **Global 17-Vertebrate Lifespan Correlations (`Verts_Raw` & `Verts_FWL_GC`)** | All 8 metrics fail global BH-FDR ($`q_{\mathrm{BH}} \in [0.528, 0.948]`$) — **refutes any single universal vertebrate longevity scalar** | **`NULL_RESULT`** |
| **Within-Mammals Univariate Correlations (`Mammals_Raw`, `n = 6`)** | All 8 metrics fail global BH-FDR ($`q_{\mathrm{BH}} \in [0.615, 0.879]`$) | **`NULL_RESULT`** |
| **Immortal Cnidaria Shared Syntax (`THM-L8f`, *Hydra × Turritopsis*)** | Raw $`W_{-+}`$ cosine `+0.797` collapses to Beyond-$`M_2`$ `+0.342` ($`\Delta = -0.456`$) — compositional AT-richness mirage | **`NULL_RESULT`** |

### 6.4. Confounder Control Status: Implemented (`v1.5.0`) vs. Next Open-Science Milestones (`v1.6`)

| Control Layer | Status | Exact Implementation / Next Milestone |
| :--- | :---: | :--- |
| **GC% & Sequence Length Partial Controls (FWL)** | **IMPLEMENTED (Zero-RNG)** | `exact_ols_gc_resid_spearman()`, `exact_fwl_partial_spearman_multi()` |
| **Dinucleotide ($`M_1`$) & Trinucleotide ($`M_2`$) Removal** | **IMPLEMENTED (Zero-RNG)** | `exact_markov1_from_dinuc_counts()`, `exact_markov2_from_trinuc_counts()`, `cos_Beyond-M2` |
| **Zero-Censoring Pooled Ortholog Red-Team Check** | **IMPLEMENTED (Zero-RNG)** | `run_pooled_ortholog_redteam_check()` (`--pooled-ortholog-check`, strictly shared genes across all 12 vertebrates) |
| **11 Matched Within-Clade Longevity Contrasts (`THM-L7b`)** | **IMPLEMENTED (Zero-RNG)** | `MATCHED_CLADE_CONTRASTS` (incl. `Aldabra 190y vs Softshell 25y`; `Rockfish 205y vs Killifish 0.6y`; mass-matched `Naked Mole-Rat 37y vs Mouse 4y`; `Human 122.5y / Blue Whale 110y vs Mouse 4y`; `Ocean Quahog 507y vs Pacific Oyster 20y`; `Hydra / Turritopsis vs Fruit Fly`; `Black Garden Ant 28.8y / Lobster 100y vs Fruit Fly`; plus audited `Myotis myotis` 37y) |
| **Global Multiple-Testing Control (BH-FDR) & Split-Half Reliability** | **IMPLEMENTED (Zero-RNG)** | `benjamini_hochberg_fdr()`, `split_half` (`cos_beyond_M2_L_vs_R`) |
| **Body-Mass Allometry (`LQ`) & Phylogenetically Independent Contrasts (`PIC` / `PGLS`)** | **NEXT (`v1.6` Milestone)** | TimeTree-weighted PIC/PGLS regressing toric indices on body-mass-corrected Longevity Quotient ($`\mathrm{LQ}`$), stratifying endotherms vs. ectotherms and controlling for generation time / $`N_e`$ |
| **Within-Genome CDS vs. Intronic/Intergenic Neutral Control & Somatic Mutation Rate Test** | **NEXT (`v1.6` Milestone)** | Matched coding vs. non-coding control inside each genome + external regression against Cagan et al. (*Nature* 2022) somatic mutation rates per year |

> **Falsification Rule:** Any longevity association that fails to retain statistical significance ($`q_{\mathrm{BH}} \le 0.05`$) after $`16 \times 16`$ screen / Beyond-$`M_2`$ normalization, FWL (`GC%` + length), body-mass residualization ($`\mathrm{LQ}`$), and phylogenetic contrast correction (`PIC`) is logged openly as a **`NULL_RESULT`** in the repository (as already done above for `Verts_Raw`, `Verts_FWL_GC`, `Mammals_Raw`, and `THM-L8f`).

### 6.5. Visual Clarity Roadmap (Addressing Christophe Chauprade's Three Requests)
To complement the existing 300-DPI static figures (`fig_L1`–`fig_L10`), the next release of `longevity-codon-torus` adds three interactive HTML views (`docs/index.html`):
1. **Complete Comparative Map:** All 30 animal genomes plotted in Beyond-$`M_2`$ / Klein $`V_4`$ space with clade clusters and FWL confounder overlays;
2. **Per-Species Toric Card:** Dedicated interactive profile per species (explicitly featuring the **Aldabra giant tortoise** alongside Galápagos tortoise, blue whale, naked mole-rat, *Myotis* bat, human T2T, ocean quahog, Greenland shark, *Hydra*, and *C. elegans*);
3. **Comparative Longevity Clock / Timeline:** Unified evolutionary timescale mapping maximum lifespan ($`T_{\max}`$), Longevity Quotient ($`\mathrm{LQ}`$), multi-lag decay ($`d = 3\text{--}90`$ bp), and the **17-pair Toric Evolutionary Slowdown Clock**.

---

## 7. Seven-Tier Epistemic Status Taxonomy (Anti-Numerology Guardrails)

| Status Tag | Strict Operational Definition | Allowed as Proven Prediction? |
| :--- | :--- | :---: |
| `EXACT_MATH` | Algebraic, group-theoretic, or combinatorial identity verified by proof and startup self-tests (e.g., 32 mirror pairs; Klein $`V_4`$ `1056+1024+1024+992`; $`\Pi_{\mathrm{env}}`$ `496+3600` complement vs. coding $`\mathrm{df} = (N_{\mathrm{sense}} - 1)^2 = 3600`$; `447/512`, `1/32`, `705/256`; COSMIC-96 5-level spectrum). | Yes |
| `DERIVED_FROM_POSTULATES` | Deductive consequence of explicitly numbered postulates with `external_reference = None`. | Yes |
| `EMPIRICAL_TEST` | Deterministic, out-of-sample measurement on public databases (NCBI RefSeq, T2T-CHM13v2.0, COSMIC) with explicit statistical bounds and FDR correction. | No (Observation) |
| `NULL_RESULT` | Test where the hypothesized signal fails to survive its analytical, compositional, or phylogenetic control — **always published openly**. | No (Falsification) |
| `ANSATZ_DIAGNOSTIC` | Exploratory heuristic, singleton match, or unconfirmed parameter combination. | No |
| `VISUAL_RHYME` | Qualitative cross-scale structural analogy; explicitly **not** evidence or a derivation. | No |
| `OPEN_CONJECTURE` | Mechanistic or evolutionary hypothesis requiring experimental, somatic-rate, or phylogenetic validation. | No |

---

## 8. Reproducing Every Definition Directly from Code

Every mathematical identity and statistical audit in this lexicon is 100% open-source, deterministic, and verifiable on a consumer laptop:

```bash
# 1. Part VI — 30-Species Longevity, Immortals & Aldabra Giant Tortoise Engine (longevity-codon-torus)
python3 tortoise_longevity_torus_v1_0.py --self-test             # 64/64 Zero-RNG algebraic tests
python3 tortoise_longevity_torus_v1_0.py --pooled-ortholog-check # Zero-censoring FWL (GC + Length) control
python3 tortoise_longevity_torus_v1_0.py --extremes-audit        # 30-species Animal Kingdom Atlas (THM-L7)
python3 tortoise_longevity_torus_v1_0.py --deep-analysis         # 7-lag memory, null-tower & 17-pair Clock (THM-L8)

# 2. Parts I–III — Coding Codon-Torus Syntax, Duplex Forensics & 100-Species Spectrum (codon-torus-syntax)
python3 super_codon_proof_v14_8.py --self-test
python3 super_codon_proof_v14_8.py --p53-audit
python3 super_codon_proof_v14_8.py --chimera-audit
python3 codon_torus_real_audit_v3_bnt162b2.py --bnt162b2-only
python3 codon_memory_spectrum_v3.py --self-test

# 3. Parts IV–V — 24-Chr Human T2T Atlas (D1–D19) & 33-Virus / 28-Locus Oncogenomics (V1–V20)
python3 human_t2t_atlas_v2_9_1.py --self-test                    # 101/101 Zero-RNG tests
```

---
*Open science. Exact definitions. Zero-RNG algebraic invariants. Zero black boxes.*
