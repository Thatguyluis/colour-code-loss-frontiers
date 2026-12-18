# Record of the reference checks

This file records how each reference of the paper was checked before posting.

**Who and when.** The checks were made on 18 December 2026 by AI agents (Claude, Anthropic) working for the author, through the registries named below. The author directed the checks; he did not open every record himself. This record is here so that a reader can repeat any check.

**Registries read.** The arXiv API (titles, authors, versions), Crossref (with its retraction and correction fields), OpenAlex (with its retraction field), the DOI handle service, PubMed Central, and the publishers' own pages. A VERIFIED row means that the work exists under the identifier given, with the authors, title, venue, volume, pages and year given. Where the paper relies on a specific statement inside a work, that statement was read in the work itself; the two cases are below the table.

## The 12 references

| Reference | Verdict | The record |
|---|---|---|
| Liu, Tan, Huang, Acar, Zhou, Zhao, arXiv:2603.04156 | VERIFIED | arXiv API, v3: "Low-Overhead Surface Code with Delayed Atom-Loss Detection via Pauli Envelope", Pengyu Liu, Shi Jie Samuel Tan, Eric Huang, Umut A. Acar, Hengyun Zhou, Chen Zhao |
| Kishony, Fowler, arXiv:2603.28852 | VERIFIED | arXiv API, v1: Gilad Kishony, Austin Fowler, title as cited |
| Ehatamm, Lee, Wu, Tao, arXiv:2605.16523 | VERIFIED | arXiv API, v1: Mattias Ehatamm, Yi Lee, Xiaodi Wu, Runzhou Tao |
| Ye, Palsberg, arXiv:2611.12985 | VERIFIED | arXiv API, v2: John Zhuoyang Ye, Jens Palsberg |
| Bombin, Martin-Delgado, PRL 97, 180501 (2006) | VERIFIED | Crossref 10.1103/PhysRevLett.97.180501, "Topological Quantum Distillation", 2006, vol. 97 |
| Steane, Proc. R. Soc. Lond. A 452 (1996) | WRONG DETAIL, FIXED | Crossref 10.1098/rspa.1996.0136: the title is "Multiple-**particle** interference and quantum error correction" with a hyphen, pages 2551-2577. Both are corrected in the paper |
| Gidney, Stim, Quantum 5, 497 (2021) | VERIFIED | Crossref 10.22331/q-2021-07-06-497, vol. 5, p. 497 |
| Calderbank, Shor, PRA 54, 1098 (1996) | VERIFIED | Crossref 10.1103/PhysRevA.54.1098, pages 1098-1105 |
| Horsman, Fowler, Devitt, Van Meter, NJP 14, 123011 (2012) | VERIFIED | Crossref 10.1088/1367-2630/14/12/123011 |
| Wu, Kolkowitz, Puri, Thompson, Nat. Commun. 13, 4657 (2022) | VERIFIED | PMC9363413 and DOI 10.1038/s41467-022-32094-6; article number 4657; no retraction or correction notice |
| Aaronson, Gottesman, PRA 70, 052328 (2004) | VERIFIED | Crossref 10.1103/PhysRevA.70.052328 |
| de Moura, Ullrich, CADE 28, LNCS 12699, 625-635 (2021) | VERIFIED | DOI 10.1007/978-3-030-79876-5_37, pages 625-635; the book page for 10.1007/978-3-030-79876-5 gives "Automated Deduction - CADE 28", LNCS volume 12699, 2021 |

Retraction fields were read for the nine Crossref and OpenAlex records and for the PMC
record. arXiv preprints carry no such field; none of the four is marked withdrawn.

### The locator claim about Kishony and Fowler

The paper says their circuit-level distance is $d - \lfloor (d+3)/6 \rfloor$, which is 6
at $d = 7$, for a one-auxiliary-per-face family with separate X and Z rounds. The
abstract of arXiv:2603.28852 says only that the circuit "preserves the full
circuit-level distance" in the bulk, which at first reading contradicts our sentence. The
body settles it: Section II says "we verify numerically that, up to d=13, the
circuit-level distance is given by" that formula, and that the distance along the
boundaries is asymptotically reduced by a factor 5/6, and the paper states that "the X and
Z stabilizers are measured in separate rounds". The claim is therefore correct, but it is
a numerical verification and not a theorem. The paper now says
"(a formula they verify numerically up to $d = 13$)".

### The claim about Appendix F of Liu et al.

The paper says that Appendix F of arXiv:2603.04156 states the pairing condition for general CSS codes and that its authors believe it can be relaxed by alternating extraction orders, without working the relaxation out. This was read in the arXiv HTML version of that paper on 18 December 2026: Appendix F, "Extension to Other CSS Codes", gives the condition (its Definition 5) and says that the authors "believe these assumptions can be relaxed" by different alternating extraction orders in time. Appendix F does not call this future work; the paper's explicit future-work statement is in its Appendix G. An earlier draft of our paper said "as future work" for Appendix F; that was corrected before posting.

### The descriptions of Lean-QEC and of Ye and Palsberg

The paper describes these two works in one sentence each. Both descriptions were checked on 18 December 2026 against the abstracts on arXiv. Lean-QEC (arXiv:2605.16523) is a Lean 4 formalization of stabilizer-code theory that gives machine-checked distance certificates for codes, not for circuits. Ye and Palsberg (arXiv:2611.12985) give Lean 4-mechanized circuit-level distance certificates, parametric in the distance, for rotated and unrotated surface codes and toric codes, under a Pauli error model with no loss. Neither abstract mentions atom loss or erasure, which is what the paper's sentence of non-awareness rests on; that sentence is a statement of non-awareness, not the result of an exhaustive search.

## What this record does not cover

A VERIFIED row says that the work exists and is cited correctly. It does not say that the work's own results are correct; the paper relies on the statements above and on nothing else inside the cited works.
