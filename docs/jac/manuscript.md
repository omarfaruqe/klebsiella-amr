# A targeted *mgrB* integrity check for genomic detection of colistin resistance in *Klebsiella pneumoniae*: development and external validation

**Running title:** *mgrB* integrity and colistin resistance

Md Omar Faruqe and Md Humayun Kabir

Department of Computer Science and Engineering, University of Rajshahi, Rajshahi 6205, Bangladesh

ORCID: Md Omar Faruqe, 0000-0002-1226-7226; Md Humayun Kabir, 0000-0002-2640-2361

**Corresponding author.** Md Humayun Kabir, Department of Computer Science and Engineering,
University of Rajshahi, Rajshahi 6205, Bangladesh. Tel: [TO BE SUPPLIED];
Fax: [TO BE SUPPLIED]; E-mail: hkj_cse@ru.ac.bd

**Keywords:** colistin, *Klebsiella pneumoniae*, *mgrB*, antimicrobial resistance, whole-genome
sequencing, insertion sequences

**Word count:** 3444 words, Introduction to end of Discussion (limit 3500). Synopsis 250 words
(limit 250). Three tables, two figures, 16 references.

## Synopsis

**Objectives.** Colistin resistance in *Klebsiella pneumoniae* arises predominantly from loss of
function of the chromosomal regulator *mgrB* rather than from an acquired gene, and is poorly
detected by standard screens. We asked whether a targeted check of *mgrB* structural
integrity recovers this missed resistance, and whether it transfers to an independent collection.

**Methods.** We assembled 6652 public *K. pneumoniae* genomes carrying laboratory susceptibility
results and re-interpreted every MIC under EUCAST v16.1. The MgrB reference protein was aligned to
each assembly and the locus classified as intact, missense or disrupted, the disrupted categories
including contig breaks diagnostic of insertion-sequence (IS) insertion into this 144 bp gene. Rules
were applied, frozen, to 263 non-overlapping NCBI Pathogen Detection isolates.

**Results.** Adding mechanism-specified *mgrB* disruption raised colistin sensitivity from 28.3% to
56.7% for AMRFinderPlus and from 39.5% to 45.5% for Kleborate, at ≥95% specificity. Breaks lay a
median of 79 bp from *mgrB* against 80 kb in genomes with intact *mgrB*, were multi-copy within
their own assemblies and recurred across unrelated isolates, supporting IS disruption. A missense
tier plausible in sample added 0.9 points when variants were selected out-of-sample. The unfitted
disruption rule ranged from 39.5% to 70.6% sensitivity between collections. Externally the frozen
rule reached 77.8% sensitivity (95% CI 67.6–85.5), 99.5% specificity.

**Conclusions.** Asking whether *mgrB* is whole, rather than which genes are present, recovers
colistin resistance that gene screens miss, and the gain replicates out of sample. The mechanistic
composition of colistin resistance nonetheless differs between collections, bounding what any rule
achieves.

## Introduction

*Klebsiella pneumoniae* is among the bacterial pathogens responsible for the greatest number of
deaths attributable to antimicrobial resistance worldwide.^1^ For most drug–organism combinations in
this species, resistance is conferred by acquired genes or well-characterised target mutations, and
tools such as AMRFinderPlus^2^ and Kleborate^3^ detect them reliably. Colistin is the conspicuous
exception, and the exception matters clinically: colistin is a last-line agent against
carbapenem-resistant isolates,^4^ and resistance arises predominantly not from an acquired gene but
from loss of function of *mgrB*, a 47-codon chromosomal gene encoding a negative regulator of the
PhoPQ two-component system. Loss of MgrB de-represses PhoPQ, modifying lipid A and reducing
colistin binding.^4,5^ Plasmid-borne *mcr* genes provide an acquired route and are globally
disseminated,^6^ but account for a minority of colistin-resistant *K. pneumoniae*.

The commonest route to *mgrB* loss is insertion-sequence (IS) transposition into the gene,^5^ which
creates a specific detection problem. An IS element inserted into a 144 bp coding sequence is
typically longer than the repeat a short-read assembler can resolve, so the assembly breaks inside
*mgrB*. A gene-presence screen finds no acquired colistin determinant; a point-mutation screen finds
no codon change, because the alignment simply ends. The genome appears wild type at the one locus
that matters. A screen that asks whether a locus is whole, rather than which genes are present,
should therefore recover resistance that conventional screens miss.

Two further issues complicate measuring how well genotype predicts colistin phenotype on public
data. Deposited labels mix interpretive standards, so identical MICs can be reported susceptible
under one CLSI revision and resistant under EUCAST, and the resulting noise is easily mistaken for
genotype error. And public collections are dominated by outbreak investigations and surveys of
high-risk clones, so performance measured within one collection need not hold in another.^7^

We therefore specified a targeted *mgrB* integrity check designed around the assembly-break failure
mode, quantified what it adds to two widely used genotyping tools on 6652 genomes with harmonised
labels, tested the IS interpretation of the assembly-inferred categories, measured how far the
unfitted rule transfers between collections, and validated it frozen on an independent cohort.

## Materials and methods

### Cohort assembly and provenance

All *K. pneumoniae* (taxon 573) antimicrobial resistance phenotype records were downloaded from the
BV-BRC `genome_amr` endpoint (snapshot 2026-10-22; 1 840 793 records, 39 598 genomes). Retrieval
re-run the following day reproduced byte-identical output. Every data pull writes a manifest
recording the query, timestamp, record count and checksum. Only records with
`evidence = "Laboratory Method"` were used as labels (85 291 records, 7276 genomes); computational
predictions deposited in the same database were excluded as circular.

### Label harmonisation

Labels follow the EUCAST Clinical Breakpoint Tables v16.1.^8^ Each record carrying an MIC was
re-interpreted (S if MIC ≤ s_le, R if MIC > r_gt, else I) rather than accepting the deposited call;
censored measurements that cannot be resolved against the breakpoint yield no label. Records
deposited without an S/I/R call were uninterpreted measurements rather than missing data, and
re-interpretation added 598 labelled genomes for colistin, 1921 for meropenem, 959 for
ciprofloxacin and 560 for gentamicin. Where both a deposited and a re-interpreted call existed they
agreed in 92.9–97.2% of records.

Three policies were fixed in advance and recorded in the repository: intermediate and conflicting
labels are excluded; colistin labels are restricted to broth microdilution, the only method EUCAST
accepts for colistin MICs; and study-level label sets judged implausible on review are flagged and
excluded with evidence recorded. One flag applied, to the gentamicin labels of a BioProject in
which 63 isolates carrying the 16S rRNA methyltransferase *rmtB* were reported at an MIC of 1 mg/L.
Tigecycline has no EUCAST breakpoint for *K. pneumoniae*, so deposited calls were used.

### Assembly quality control and genotyping

Assemblies were required to be *K. pneumoniae* by both species field and genome name, 5.0–6.5 Mb,
≤500 contigs, N50 ≥20 kb, and CheckM^9^ completeness ≥95% with contamination ≤5%. Agreement between
the species field and the genome name was required, so that internally inconsistent BV-BRC records
are excluded.

Assemblies were downloaded from BV-BRC^10^ by genome identifier rather than by NCBI assembly
accession, because many quality-control-passing genomes carry no such accession, and were validated
for format and length. AMRFinderPlus 4.2.7^2^ (database 2026-08-07.1) was run in nucleotide mode
with `--organism Klebsiella_pneumoniae --plus`, and Kleborate 3.2.4^3^ with Kaptive 3.2.2^11^ using
the `kpsc` preset. Tool calls were verified to be identical on two machines running different
operating systems and processor architectures.

### Rule-based prediction

Per-drug rules were specified from tool output before phenotype comparison: *mcr* or
*mgrB*/*pmrAB*/*phoPQ* determinants for colistin; acquired carbapenemase for meropenem; QRDR
mutation or acquired quinolone gene for ciprofloxacin; aminoglycoside-modifying enzyme or 16S rRNA
methyltransferase for gentamicin; acquired *tet(X)* or *tmexCD-toprJ* for tigecycline. After a
524-genome pilot, two tool-annotation artefacts were corrected: the intrinsic chromosomal *oqxAB*
pump is excluded for all drugs, and efflux-regulator variants (*oqxR*, *ramR*, *acrR*) are reported
as a separate tier.

### Targeted *mgrB* integrity check

The MgrB reference protein (WP_002911375.1, 47 aa) was searched against each assembly with
tblastn^12^ (e-value ≤1e-5, hits ≥10 aa) and the best hit classified as **intact** (full-length, no
residue differences); **missense** (full-length with substitutions); **premature stop**;
**frameshift or indel** (two fragments on one contig <300 bp apart); **assembled insertion** (two
fragments >300 bp apart); **split contigs**; **contig break** (alignment terminating at a contig
edge); **partial**; or **absent**. All categories except intact and missense count as disrupted. The
split-contigs, contig-break and partial categories are the assembly signature of IS insertion
described above.

Residue differences are enumerated by direct comparison of aligned sequences, ignoring query
position 1, because tblastn translates alternative start codons (GTG, TTG) as V or L rather than M.
Classifying variants by percentage identity instead produces a systematic artefact at the start
codon.

### Testing the insertion-sequence interpretation

The split-contigs, contig-break and partial categories are inferences from assembly structure, so we
tested three predictions that follow from IS insertion but not from incidental fragmentation.
Position: the break should coincide with *mgrB*, compared against genomes with intact *mgrB*.
Repetitiveness: sequence at the *mgrB*-adjacent contig end should have copies elsewhere in the same
assembly; because contig ends are repeat-enriched in general, this was compared against randomly
chosen other contig ends in the same assemblies, truncated to each genome's *mgrB* flank length.
Recurrence: the same sequences should appear at *mgrB* in unrelated isolates. Flanks were up to 600 bp
of contig end adjacent to *mgrB* (minimum 50 bp), compared by blastn at ≥95% identity (within genome)
or ≥90% (between genomes) over ≥80% of the flank.

### Validating the rule

Because three disruption categories are inferred from assembly structure, we tested whether the
association with phenotype could reflect assembly fragmentation by comparing contig counts and N50
between calls, and by stratifying the colistin association on assembly-quality quartile.

Because the decision to treat missense variants as resistance-predicting was made after observing
their enrichment in this cohort, we re-estimated that tier by leave-one-study-out: variants were
selected on training studies only (≥3 genomes, >50% resistant) and applied to the held-out study.
The disruption tier, being mechanism-specified and fitted to nothing, was evaluated in the same
framework for comparison, so its spread across held-out studies measures transfer rather than
overfitting. Sensitivity and specificity carry 95% Wilson intervals.^13^

### External validation

Leave-one-study-out within BV-BRC holds out a study but not an aggregator: every such study was
curated the same way and was available to us when the rule was specified. To test the rule on
genomes whose phenotypes we had no access to, we assembled a cohort from NCBI Pathogen Detection,
joining submitted susceptibility results (`pdbrowser.ast`) to isolate records
(`pdbrowser.isolates`) for the assembly accession, since neither table carries both the MIC and the
accession. All *K. pneumoniae* colistin results with an assembly accession were retrieved.

Because BV-BRC ingests from NCBI, overlap was removed first: isolates matching our cohort by
BioSample accession, or by assembly accession ignoring the version suffix, were excluded. Labels
were re-derived from the submitted MIC under the same pinned EUCAST table used internally, never
taken from the submitted phenotype; isolates without a usable MIC were retained as a separate
stratum carrying the submitter's own interpretation. Assemblies were downloaded from NCBI Datasets
and verified against each archive's md5. Both tools were run through the identical pipeline code as
the internal cohort, and the rules imported unchanged from the analysis module. Nothing was
refitted, reselected or thresholded for this cohort.

## Results

### Cohort and the colistin gap

Of 6817 labelled genomes, 6652 passed quality control; 63% (4190/6652) carry no NCBI assembly
accession, which is why assemblies were retrieved by BV-BRC identifier. Requiring agreement between
the species field and the genome name removed four genomes with internally inconsistent records, one
independently confirmed as *Citrobacter freundii*. The cohort is structurally non-random, as
expected: two BioProjects contribute 44% of genomes and the ten commonest sequence types account for
52%. Harmonised labels comprised colistin 1528 broth-microdilution (367 R/1161 S), meropenem 5541
(1854/3687), ciprofloxacin 4640 (3441/1199), gentamicin 4760 (2113/2647) and tigecycline 948
(261/687).

Gene screens detected the determinants of three drugs well and colistin poorly (Table 1). The two
tools agree on 97.8–99.9% of genome–drug pairs for every drug except colistin (87.8%), the one drug
where they differ in what they look for: Kleborate's higher sensitivity derives from MgrB truncation
calls that AMRFinderPlus's point-mutation screen does not make. For colistin, 263 of 367 resistant
genomes carried no AMRFinderPlus determinant at all.

**Table 1.** Sensitivity and specificity of each gene screen per drug, on harmonised labels.

| Drug | AMRFinderPlus sensitivity | specificity | Kleborate sensitivity | specificity |
|---|---|---|---|---|
| Ciprofloxacin | 98.8% (98.4–99.1) | 88.2% | 98.7% | 88.4% |
| Meropenem | 96.7% (95.7–97.4) | 91.2% | 96.5% | 91.3% |
| Gentamicin | 85.1% (83.6–86.6) | 94.9% | 81.4% | 95.8% |
| **Colistin** | **28.3% (24.0–33.2)** | 97.8% | **39.5% (34.6–44.6)** | 96.3% |
| **Tigecycline** | **2.7% (1.3–5.4)** | 100.0% | **0.0%** | 100.0% |

### A targeted *mgrB* check recovers part of the gap

Across all 6652 genomes *mgrB* was intact in 6056, missense in 129 and disrupted in 467, the last
dominated by the predicted assembly signatures: split across contigs (162), partial (153), premature
stop (73), absent (34), frameshift or indel (27), contig break (13) and assembled internal insertion
(5). Disruption tracked phenotype strongly (Table 2).

**Table 2.** *mgrB* status against colistin phenotype among the 1528 genomes with
broth-microdilution labels (24% resistant overall).

| *mgrB* status | Resistant | Susceptible |
|---|---|---|
| Disrupted | 153 | 41 |
| Missense | 70 | 13 |
| Intact | 144 | 1107 |

Classification required comparing aligned residues directly. An initial implementation using
percentage identity called 6048 genomes missense at exactly 97.9% identity, a single artefactual
mismatch arising because tblastn translates alternative start codons as V or L rather than M;
ignoring query position 1 removes it.

Adding mechanism-specified disruption raised sensitivity for both gene screens while costing little
specificity (Figure 1; exact values with intervals in Supplementary Table S1). The increment is
large against AMRFinderPlus (+28.4 points, 28.3% to 56.7%) and modest against Kleborate (+6.0
points, 39.5% to 45.5%), which already detects MgrB truncation by sequence coverage. Kleborate is
the appropriate comparator for the state of the art, and the honest gain is therefore six points.
Notably, the *mgrB* check used alone, with no gene screen, slightly exceeds Kleborate alone.

![Figure 1](../../reports/figures/colistin_mgrb_light.png)

**Figure 1.** Colistin sensitivity and specificity for each rule, with and without the targeted
*mgrB* disruption check. Dots are point estimates, bars 95% Wilson intervals; broth-microdilution
labels (n = 1528; 367 resistant). The specificity axis begins at 85%.

Alt text: Scatter plot of sensitivity against specificity for four colistin rules. Adding the *mgrB*
disruption check moves AMRFinderPlus from 28.3% to 56.7% sensitivity and Kleborate from 39.5% to
45.5%, while specificity falls only slightly and remains above 95% for every rule.

The association is not an assembly artefact. Median contig counts were similar between calls
(disrupted 116, intact 104, missense 108), and stratifying on assembly fragmentation left the
association intact (Table 3); the gap is widest, not narrowest, among the least fragmented
assemblies. Disruption calls inferred from assembly structure behaved similarly to sequence-level
calls (76% versus 86% resistant, against 12% for intact *mgrB*), indicating that the assembly-break
categories carry genuine signal.

**Table 3.** Colistin resistance by *mgrB* status within quartiles of assembly fragmentation.

| Contig quartile | *mgrB* intact, % resistant | *mgrB* disrupted, % resistant |
|---|---|---|
| Q1 (fewest contigs) | 4% (n=337) | 81% (n=32) |
| Q2 | 8% (n=315) | 69% (n=48) |
| Q3 | 17% (n=292) | 83% (n=65) |
| Q4 (most contigs) | 18% (n=307) | 82% (n=49) |

### The contig breaks carry insertion-sequence signatures

Among the 328 genomes whose *mgrB* disruption was inferred from assembly structure, the break
coincided with the gene: median distance from the *mgrB* fragment to the contig end was 79 bp, with
63% within 100 bp and 87% within 1 kb. In 328 matched genomes with intact *mgrB*, the gene lay a
median of 80 470 bp from any contig end, and none were within 100 bp. Whatever terminates these
assemblies is located at *mgrB* specifically.

The adjacent sequence behaved like a mobile element. Of 255 genomes with at least 50 bp of flank, 82%
had a high-identity copy elsewhere in their own assembly and 72% had three or more (median 5),
against 66% and 35% (median 2) for length-matched random contig ends from the same assemblies. And
249 of 255 flanks (98%) matched a flank from a different genome, which idiosyncratic assembly
artefacts would not.

Together these support the interpretation that the assembly-inferred categories represent IS
insertions in *mgrB*. They do not identify which element is involved, nor confirm insertion in any
individual genome.

### A plausible missense tier does not survive out-of-sample selection

Missense variants were enriched among resistant isolates — M27K (25 R/3 S), T21N (9/0), N42Y (7/0),
K43I (7/0), C28W (4/1), C39G (3/0) — and C28 and C39 are the two cysteines of this small lipoprotein,
so a structural rationale was readily available. Counting missense as resistance-predicting raised
in-sample sensitivity of the *mgrB* check from 41.7% to 60.8%, an apparent gain of 19.1 points.

Under leave-one-study-out selection the tier added 0.9 points (47.0% to 47.9%). The apparent benefit
was almost entirely an artefact of selecting variants on the same data used to evaluate them. We
therefore exclude the missense tier from all reported rules. We report this negative result because
the failure mode is instructive: the variants were individually plausible, the structural rationale
was real, and the in-sample improvement was large and would have survived cross-validation that did
not group by study.

### Mechanism composition differs between collections

The disruption tier is fitted to nothing, so its leave-one-study-out performance measures transfer
rather than overfitting. It varied substantially (Figure 2; per-study values in Supplementary Table
S2). In the largest collection, *mgrB* disruption accounts for under 40% of colistin resistance; in
another it accounts for over 70%. Since nothing is fitted, this is a statement about the isolates:
the mechanistic composition of colistin resistance genuinely differs between collections, presumably
reflecting differences in clonal background, geography and selection history. Any fixed rule
inherits this limit.

![Figure 2](../../reports/figures/colistin_transfer_light.png)

**Figure 2.** Sensitivity of the *mgrB* disruption rule in each held-out study. The rule is
mechanism-specified and fitted to nothing, so the spread reflects differing mechanistic composition
between collections rather than overfitting.

Alt text: Dot plot of *mgrB* disruption rule sensitivity across held-out studies, ranging from 39.5%
in the largest collection to 70.6% in another, with wider intervals for the smaller studies.

### The rule transfers to an external collection, which is composed differently

Of 355 NCBI colistin results, 84 (23.7%) were already in our cohort and were excluded, leaving 271
held out. Kleborate's species check rejected six that NCBI's taxgroup labels *K. pneumoniae*: all six
are *Klebsiella aerogenes*, four of them complete single-contig genomes, so this is misassignment
rather than poor assembly, and AMRFinderPlus processed all six without complaint. A cohort built from
NCBI taxgroups without an independent species check therefore inherits a 2.2% contamination rate
from a source that does not flag it.

Of the 270 held-out isolates with a usable label, those six and one intermediate isolate were
excluded, leaving 263 (81 resistant, 182 susceptible). The frozen rule reached 77.8% sensitivity
(95% CI 67.6–85.5) at 99.5% specificity, against 56.7% (51.6–61.7) internally; restricting to the
251 isolates with MIC-derived labels gave 78.3% (67.2–86.4). The rule therefore transfers, and the
external estimate is higher than the internal one with non-overlapping intervals.

The reason is composition, not rule quality. The *mgrB* component performed almost identically in the
two collections (45.7% versus 41.7% alone), while AMRFinderPlus alone rose from 28.3% to 50.6%. Among
the 81 resistant isolates, 26 were explained by an AMRFinderPlus determinant alone, 22 by *mgrB*
disruption alone, 15 by both, and 18 (22.2%) by neither. The determinants were predominantly
chromosomal point mutations in AMRFinderPlus's catalogue rather than acquired genes: *pmrB* T157P in
10 isolates, *mgrB* nonsense and frameshift alleles in 12, *crrB* substitutions in 4, and single
substitutions in *pmrA* (two isolates), *pmrB* S85R, *phoQ* and *lapB*, with only 9 isolates carrying
any *mcr* gene. Correspondingly, the largest disrupted *mgrB* category here was premature stop (11
genomes), where internally it was the assembly-structural categories. Point substitutions are what
AMRFinderPlus detects and insertion-driven disruption is what it misses, so a collection weighted
toward the former leaves the off-the-shelf tool less to miss and the targeted check less to add. The
check still added 27.2 points over AMRFinderPlus alone, explaining 22 resistant isolates it missed,
so the internal contribution replicates out of sample.

Two secondary results follow. The missense tier added 1.2 points externally (77.8% to 79.0%, on three
isolates) against 10.6 points in sample, independently confirming the decision to discard it. And the
22.2% of external resistant isolates left unexplained is close to the internal picture, so the
unexplained fraction is a property of the mechanism catalogue rather than of one collection.

## Discussion

A check of a single 47-codon locus recovers 28 points of colistin sensitivity over AMRFinderPlus —
though only six over Kleborate, which already detects truncation, and the six-point figure is the one
that should be quoted. The mechanism is instructive even where the increment is modest: the categories
carrying most signal are not sequence features but assembly artefacts, contig boundaries that are
diagnostic because an IS element has landed in a very short gene. Three independent lines of evidence
support that reading — the breaks sit a median of 79 bp from *mgrB* against 80 kb in intact genomes,
the adjacent sequence is multi-copy within its own assembly beyond what length-matched contig ends
show, and 98% of these sequences recur in unrelated isolates. Screens that ask which genes are present
cannot see this; a screen that asks whether a locus is whole can. That generalises to any determinant
whose loss, rather than presence, confers the phenotype.

The missense tier is a cautionary result worth reporting in full. The variants were individually
plausible, several fell on structurally critical cysteines, and the in-sample gain was 19 points.
Out-of-sample it was one. Nothing about the biology was obviously wrong; what was wrong was that the
variants were chosen by looking at the same isolates used to score them. We suspect this failure mode
is common in curated resistance-determinant catalogues assembled from observational association, and
it is invisible to any validation scheme that does not group by study.

The heterogeneity result is the least avoidable. With nothing fitted, the same mechanism-specified
rule achieved 39.5% sensitivity in one collection and 70.6% in another, and the external cohort
differed again, being weighted toward point substitutions rather than insertions. Colistin resistance
is simply constituted differently in different isolate sets, which bounds what any fixed rule can
achieve and means a single pooled sensitivity figure should not be read as a property of the method.
Reporting per-collection performance, and validating on a de-overlapped external cohort, are both
achievable from public data and both change the number one would quote.

Harmonisation of breakpoints deserves emphasis, because roughly a third of our usable labels existed
not as S/I/R calls but as uninterpreted MICs, re-interpreting which added 598 colistin-labelled
genomes. For colistin the CLSI and EUCAST breakpoints effectively coincide, so harmonisation altered
one label among the 355 external records; it did little work here but was necessary to establish
that, and an evaluation that mixes standards reports a number whose provenance a reader cannot
assess.

### Limitations

Public surveillance data over-represent outbreaks and high-risk clones; two BioProjects supply 44% of
our genomes, and prevalences here are not population estimates. Residual label error remains beyond
the one flagged study. Determinant calls are presence/absence from assemblies: copy number,
expression, plasmid context and promoter-region insertions are not represented, and the 144
colistin-resistant isolates with intact *mgrB* coding sequence likely include promoter insertions we
cannot see. While the positional, repeat-content and cross-genome evidence collectively supports the
IS interpretation, we did not identify which element is involved or confirm insertion in any
individual genome; that requires an IS reference database or long-read assemblies, neither of which
we generated, so the mechanistic label on those categories remains an inference. The external cohort
did not advance this question: only one of its genomes fell into the assembled-insertion category.

That cohort is also small (263 isolates, 81 resistant), so its sensitivity interval spans 18 points,
and its isolates are those whose submitters chose to deposit colistin results, over-representing
collections curated for characterised mechanisms; its higher sensitivity should be read as an
estimate on a mechanism-weighted collection rather than a field estimate, the internal and external
figures bracketing rather than superseding one another. Thirteen isolates retain the submitter's own
interpretation, though excluding them changed sensitivity by 0.5 points.

Most importantly, this study measures discrimination, not clinical usefulness, and the two come apart.
Sensitivity and specificity are properties of the rule; predictive values also depend on how common
resistance is in the population tested, and 24% of our colistin-tested genomes are resistant — a
surveillance figure far above most clinical settings. Applying the internal rule's 56.7% sensitivity
and 95.2% specificity at a 2% prevalence gives a positive predictive value of 19.4%: four in five
genotype-positive isolates would not be resistant. At our own cohort's prevalence the complementary
error dominates, with a negative predictive value of 87.4%, meaning 12.6% of genotype-negative
isolates are resistant. For a last-line agent these two errors are not interchangeable — withholding
colistin unnecessarily and administering it ineffectively carry different costs — and we performed no
decision analysis weighing them. Nothing here establishes that genotypic prediction should inform
colistin therapy, and we make no such claim: the rule's value is in detection and surveillance, where
it recovers resistance that current screens miss. Predictive values across a range of plausible
prevalences are given in Supplementary Table S3.

## Acknowledgements

Generative artificial intelligence (Claude, Anthropic) was used throughout this work for drafting and
editing support, including text generation, manuscript organisation and revision of tone, and for
assistance in writing the analysis code. Candidate interpretations suggested during the analysis were
treated as hypotheses and tested empirically; several were revised or discarded where the data did not
support them. All study design decisions, verification and conclusions are the authors'. Every
reported value was checked by the authors against the underlying data, the complete analysis code and
provenance manifests are openly available and archived, and the authors accept full responsibility for
the content and integrity of the work.

## Funding

This research received no external funding.

## Transparency declarations

None to declare.

## Data availability

No new sequence data were generated. The internal cohort of 6652 genomes derives from 55 BioProjects
in BV-BRC;^14^ the external cohort derives from NCBI Pathogen Detection.^15^ Per-isolate identifiers
for every genome in both cohorts — BV-BRC genome identifier, BioSample, assembly, BioProject and SRA
run accessions — are listed in Supplementary Tables S4 and S5. Analysis code, pinned software
environments, provenance manifests recording queries, retrieval timestamps and checksums, derived
tables and figure sources are archived at Zenodo.^16^ All analyses are deterministic for a fixed seed
(20261024), and every reported figure and table regenerates from the documented pipeline.

## References

**1.** Antimicrobial Resistance Collaborators. Global burden of bacterial antimicrobial resistance in
2019: a systematic analysis. *Lancet* 2022; **399**: 629–55. https://doi.org/10.1016/S0140-6736(21)02724-0

**2.** Feldgarden M, Brover V, Gonzalez-Escalona N *et al.* AMRFinderPlus and the Reference Gene
Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response,
and virulence. *Sci Rep* 2021; **11**: 12728. https://doi.org/10.1038/s41598-021-91456-0

**3.** Lam MMC, Wick RR, Watts SC *et al.* A genomic surveillance framework and genotyping tool for
*Klebsiella pneumoniae* and its related species complex. *Nat Commun* 2021; **12**: 4188.
https://doi.org/10.1038/s41467-021-24448-3

**4.** Poirel L, Jayol A, Nordmann P. Polymyxins: antibacterial activity, susceptibility testing, and
resistance mechanisms encoded by plasmids or chromosomes. *Clin Microbiol Rev* 2017; **30**: 557–96.
https://doi.org/10.1128/CMR.00064-16

**5.** Cannatelli A, Giani T, D'Andrea MM *et al.* MgrB inactivation is a common mechanism of colistin
resistance in KPC-producing *Klebsiella pneumoniae* of clinical origin. *Antimicrob Agents Chemother*
2014; **58**: 5696–703. https://doi.org/10.1128/AAC.03110-14

**6.** Liu YY, Wang Y, Walsh TR *et al.* Emergence of plasmid-mediated colistin resistance mechanism
MCR-1 in animals and human beings in China: a microbiological and molecular biological study. *Lancet
Infect Dis* 2016; **16**: 161–8. https://doi.org/10.1016/S1473-3099(15)00424-7

**7.** Yu Y, Wheeler NE, Barquist L. Biased sampling driven by bacterial population structure
confounds machine learning prediction of antimicrobial resistance. *PLoS Biol* 2025; **23**: e3003539.
https://doi.org/10.1371/journal.pbio.3003539

**8.** European Committee on Antimicrobial Susceptibility Testing. Breakpoint tables for
interpretation of MICs and zone diameters, version 16.1, valid from 2026-06-24.
https://www.eucast.org

**9.** Parks DH, Imelfort M, Skennerton CT *et al.* CheckM: assessing the quality of microbial genomes
recovered from isolates, single cells, and metagenomes. *Genome Res* 2015; **25**: 1043–55.
https://doi.org/10.1101/gr.186072.114

**10.** Olson RD, Assaf R, Brettin T *et al.* Introducing the Bacterial and Viral Bioinformatics
Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. *Nucleic Acids Res* 2023; **51**:
D678–89. https://doi.org/10.1093/nar/gkac1003

**11.** Lam MMC, Wick RR, Judd LM *et al.* Kaptive 2.0: updated capsule and lipopolysaccharide locus
typing for the *Klebsiella pneumoniae* species complex. *Microb Genom* 2022; **8**: 000800.
https://doi.org/10.1099/mgen.0.000800

**12.** Camacho C, Coulouris G, Avagyan V *et al.* BLAST+: architecture and applications. *BMC
Bioinformatics* 2009; **10**: 421. https://doi.org/10.1186/1471-2105-10-421

**13.** Wilson EB. Probable inference, the law of succession, and statistical inference. *J Am Stat
Assoc* 1927; **22**: 209–12. https://doi.org/10.1080/01621459.1927.10502953

**14.** BV-BRC. Bacterial and Viral Bioinformatics Resource Center: *Klebsiella pneumoniae* genomes
and antimicrobial resistance phenotypes. Snapshot 2026-10-22. https://www.bv-brc.org

**15.** National Center for Biotechnology Information. NCBI Pathogen Detection: *Klebsiella
pneumoniae* isolates and antimicrobial susceptibility results. https://www.ncbi.nlm.nih.gov/pathogens

**16.** Faruqe MO. klebsiella-amr: analysis code, environments and provenance manifests. Zenodo 2026.
https://doi.org/10.5281/zenodo.24095824
