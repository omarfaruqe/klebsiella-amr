Professor Monica Slavin
Editor-in-Chief
Journal of Antimicrobial Chemotherapy

Dear Professor Slavin,

We are pleased to submit our manuscript, "A targeted *mgrB* integrity check for genomic detection
of colistin resistance in *Klebsiella pneumoniae*: development and external validation", for
consideration as an Original Article in the Journal of Antimicrobial Chemotherapy.

Colistin is a last-line agent against carbapenem-resistant *K. pneumoniae*, yet it is the one
drug for which genomic screens perform poorly. The reason is mechanistic. Resistance arises
predominantly from loss of function of *mgrB*, a 47-codon chromosomal regulator, and the commonest
route to that loss is insertion-sequence transposition into the gene. An insertion sequence is
longer than the repeat a short-read assembler can resolve, so the assembly breaks inside *mgrB*: a
gene-presence screen finds no acquired determinant, a point-mutation screen finds no codon change
because the alignment simply ends, and the genome appears wild type at the one locus that matters.

We reasoned that a screen asking whether the locus is whole, rather than which genes are present,
would recover this missed resistance. On 6652 public genomes with laboratory susceptibility
results and MICs re-interpreted under EUCAST v16.1, a targeted *mgrB* integrity check raised
colistin sensitivity from 28.3% to 56.7% for AMRFinderPlus and from 39.5% to 45.5% for Kleborate,
which already detects MgrB truncation, at specificity above 95% throughout. Three independent
lines of evidence support the insertion-sequence interpretation of the assembly-inferred
categories: the breaks lie a median of 79 bp from *mgrB* against 80 kb in genomes with intact
*mgrB*, the adjacent sequence is multi-copy within its own assembly beyond what length-matched
contig ends show, and 98% of these sequences recur in unrelated isolates. Applied frozen to 263
non-overlapping isolates from NCBI Pathogen Detection, the rule reached 77.8% sensitivity (95% CI
67.6-85.5) at 99.5% specificity, with its *mgrB* component performing as it had internally.

Two further results seem to us worth the journal's attention. A missense tier that was
individually plausible, structurally rationalisable and worth 19.1 points in sample was worth 0.9
points once variants were selected out-of-sample; we report this negative result in full. And the
same unfitted rule ranged from 39.5% to 70.6% sensitivity between collections, so the mechanistic
composition of colistin resistance differs substantially between isolate sets, bounding what any
fixed rule can achieve.

The work falls within two of the Journal's stated areas of interest. It addresses the mechanisms
and genetics of antimicrobial resistance: the regulatory mechanism by which MgrB loss de-represses
PhoPQ and reduces colistin binding, the insertion-sequence genetics underlying that loss, and the
epidemiology of how its contribution varies between collections. It also addresses the genetic
basis of antimicrobial resistance directly, by identifying a resistance lesion that is
systematically invisible to the screens in routine use and showing how to detect it.

The manuscript is original, has not been published previously, and is not under consideration
elsewhere. Both authors have approved the submission. No new sequence data were generated; all
genomes analysed are public, and per-isolate accessions for both cohorts are provided as a
supplementary workbook, with the analysis code and provenance manifests archived at Zenodo.

In the interest of transparency, we disclose that generative artificial intelligence (Claude,
Anthropic) was used for drafting and editing support and for assistance in writing the analysis
code. Candidate interpretations suggested during the analysis were treated as hypotheses and
tested empirically; several were revised or discarded where the data did not support them. All
study design decisions, verification and conclusions are our own, every reported value was checked
by us against the underlying data, and we accept full responsibility for the content and integrity
of the work.

This research received no external funding and we have no conflicts of interest to declare.

Yours sincerely,

Md. Humayun Kabir
Professor, Department of Computer Science and Engineering
University of Rajshahi, Rajshahi 6205, Bangladesh
Tel: +880 171 408 1167
E-mail: hkj_cse@ru.ac.bd

on behalf of Md Omar Faruqe and Md. Humayun Kabir
