# Post-registration notes

Checks added after the pre-registration ([`PREREG.md`](PREREG.md), committed at
`659be78` on 2026-11-14, last amended at `e165210` on 2026-11-16). Nothing here
changes `PREREG.md`, the predictions or the verdict.

## 2026-11-28: donor sex inferred from expression

Drafted with Claude Code; reviewed and adopted by Emilio.

Adopted by: Emilio Urbina

- **When and where.** This check was done after the pre-registration, after
  every result of this project had been seen, and first outside the repository
  (on the raw GEO files, 2026-11-28). `python -m scdenull.donor_sex` repeats it
  in the repository and writes `results/donor_sex.csv`.
- **Sex is inferred, not recorded.** It comes from expression, not metadata.
  Three sources were checked and give no donor sex: the h5ad, the GEO sample
  records and the main text of Kang et al. 2018. The paper's supplementary
  files were not checked.
- **Rule, chosen after seeing the data.** Female = XIST > 0 and no Y-linked UMI
  across both conditions; male = the reverse; otherwise undetermined. It is
  applied to each donor's singlets and nine Y-linked genes (RPS4Y1, DDX3Y, UTY,
  KDM5D, EIF1AY, USP9Y, ZFY, TMSB4Y, NLGN4Y).
- **Result.** All 8 donors appear female: XIST is detected in every donor and
  condition at similar levels, and no Y-linked UMI is found in any singlet
  (`results/donor_sex.csv`). Every split is therefore 4 F vs 4 F, if the
  inference is right.
- **Limits.** No donor in these samples is known to be male, so the absence of
  Y-linked counts is not checked against a positive control. The donors of each
  condition were captured in one pool, so ambient XIST could reach another
  donor's cells.
- **Relation to PREREG section 5.** That section had already found the XIST
  levels consistent with all eight donors being female, and withdrew the
  expectation of sex-linked hits because the h5ad has no Y-linked genes. This
  check uses the raw GEO matrices, which list them.
