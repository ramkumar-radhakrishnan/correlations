# Submission checklist

**Manuscript:** [`paper/manuscript.pdf`](paper/manuscript.pdf) (10 pp., source [`paper/manuscript.tex`](paper/manuscript.tex)).

**Recommended order of journals:**
1. **Advances in Applied Clifford Algebras** (Springer): best fit. Cover letter: [`submission/cover_letter_AACA.md`](submission/cover_letter_AACA.md).
2. **International Journal of Theoretical Physics** (Springer): borderline. Cover letter: [`submission/cover_letter_IJTP.md`](submission/cover_letter_IJTP.md).

Submit to **one journal at a time**.

**Supplementary material:** [`submission/supplementary_code.zip`](submission/supplementary_code.zip). It contains `verify.py` (68 checks) and `curved.py` (29 checks), with their outputs.

---

## 1. Things only you can fill in (search for `[[` in the .tex and the cover letter)

- [ ] **Authors, order, affiliations, corresponding e-mail, ORCID.** The earlier notes list A. Majhi and R. Radhakrishnan; authorship is your decision.
- [ ] **Funding statement.**
- [ ] **Author contributions** (CRediT-style is fine).
- [ ] **Competing interests.** I wrote "none". Confirm it is true.
- [ ] **AI-use disclosure.** Springer Nature asks authors to document substantive use of AI tools; check the journal's current policy. This manuscript, its calculations and the verification scripts were drafted with an AI assistant, so a disclosure is appropriate. You are also responsible for checking every statement yourself before signing.
- [ ] **Date, arXiv ID (if any), suggested referees** in the cover letter.

## 2. Things to check on the journal's page (I could not read it from here)

The Springer guideline pages redirect to a sign-in page from this environment. The search results confirmed only these points:
- Both journals use **single-blind** review.
- AACA asks for **LaTeX** and **MSC codes**.

Please verify the following on each journal's *Submission guidelines* page before uploading:
- [ ] **Abstract length.** Ours is about 200 words; Springer journals commonly allow 150–250.
- [ ] **Template.** Is the Springer Nature LaTeX template (`sn-jnl`) required at first submission, or is any well-formatted PDF accepted? If required, the content ports directly: same sections, theorems and `thebibliography`.
- [ ] **Reference style.** Numbered is used now.
- [ ] **Required declarations.** A "Statements and Declarations" section is already included.
- [ ] **Line numbers.** Included, because referees like them; remove `\linenumbers` if the journal objects.

## 3. Before you press submit

- [ ] Read the whole manuscript yourself and make sure you can defend every step. A referee will ask about:
  - Prop. 7, where the algebraic root becomes a differential equation;
  - Sect. 10, why Maxwell's equations do not contradict the result;
  - the novelty relative to Rodrigues–Wainer (2017) and Oancea–Kumar (2023).
- [ ] Re-run the checks:
  - `cd checks && python3 verify.py && python3 curved.py` (needs `sympy`, `numpy`; about 5 minutes).
- [ ] Read the key references yourself, at least:
  - Rodrigues–Wainer 2017;
  - Oancea–Kumar 2023 (arXiv:2212.04414);
  - Buchweitz–Eisenbud–Herzog 1987 (minimal-size formula);
  - Kostelecký–Lehnert 2001 (axial dispersion relation).
- [ ] Optional: post to arXiv (math-ph, cross-list gr-qc) at submission. A first-time submitter needs an endorsement.

## 4. What changed from the working draft

The working draft (git history, commit `da45410`, `paper/sqrt_eikonal.tex`) has been replaced by this manuscript:
- References to the unpublished notes are removed, together with the errata appendix. The errata stay in [`REVIEW.md`](REVIEW.md), §3. A journal paper should be self-contained.
- The "split identity" logical framing is removed. Its correct content (branches become components of one linear field) is kept as one sentence at the end of Sect. 4.
- New: an explicit *Contribution* paragraph separating classical from new results (IJTP asks for this in the abstract and introduction), a ~200-word abstract, keywords, MSC 2020 codes, Statements and Declarations, and line numbers.
- Sections are condensed. The 1+1 example now appears as a worked example, not as "the equations of the notes".
