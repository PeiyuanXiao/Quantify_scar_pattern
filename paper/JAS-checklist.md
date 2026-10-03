# Journal of Archaeological Science — submission requirements

Compiled 2026-09-07 for this manuscript. Sources are listed at the foot; the
ScienceDirect *Guide for authors* page itself is behind a bot check, so the
journal-specific figures below come from the quoted text returned by search of
that page, and the generic Elsevier requirements from Elsevier's own policy
pages. **Re-read the live guide before submitting** — these things change.

Journal: *Journal of Archaeological Science*, ISSN 0305-4403, Elsevier.
Review: single-anonymized, normally a minimum of two reviewers.

## Limits

| Item | Limit |
|---|---|
| Research article | Normally **≤ 5000 words**, excluding tables and references |
| Focus article | ≤ 2500 words (clarifies contested issues, stimulates discussion) |
| Abstract | **≤ 250 words**, one paragraph, must stand alone |
| Keywords | **≤ 6**, American spelling, no general or plural terms, one concept each |
| Highlights | **3–5 bullets, ≤ 85 characters each** including spaces |

`manuscript.qmd` enforces the highlights rule in the `highlights` chunk (the
render fails if a bullet is over-length) and prints a running body word count in
the `wordcount` chunk.

## Scope

The majority of accepted submissions are research articles in which a
**scientific technique sheds light on a clearly defined archaeological research
question or debate**. A methods paper therefore has to state the archaeological
question in the Introduction, not only the methodological one. Shorter
communications and reviews are welcome but the editors ask to be consulted
before submission.

## Structure

Sections numbered consecutively from the Introduction; subsections `1.1`,
`1.1.1`. `number-sections: true` in the YAML does this; the back matter carries
`{.unnumbered}`.

1. Introduction — objectives, adequate background, survey of relevant literature. No results or conclusions.
2. Materials and methods — enough detail to reproduce. Published methods cited, only modifications described.
3. Results — findings, not interpretation.
4. Discussion — significance of the results; avoid extensive citation of published literature. May be combined with Results.
5. Conclusions — short; may stand alone or close the Discussion.

Back matter, unnumbered, in this order:

- CRediT authorship contribution statement
- Funding
- Declaration of competing interest
- Data availability
- Acknowledgements (help received; **not** funding)
- Appendix A. Supplementary data
- Declaration of generative AI and AI-assisted technologies in the writing process — Elsevier requires this **immediately above the references**
- References

## References

Any consistent style is accepted at submission ("Your Paper Your Way"); Elsevier
applies the journal style at proof stage. Entries must carry author names,
journal or book title, article or chapter title, year, volume, and article
number or pagination. **DOIs recommended.**

In-text citation form required by the journal:

- one author — name and year
- two authors — both names and year
- three or more — first author followed by *et al.* and year

`templates/elsevier-harvard.csl` produces exactly this (`et-al-min="3"`,
`et-al-use-first="1"`), so no change is needed.

Data references — datasets used in the work — should be cited in the text and
given full entries in the reference list.

## Figures and tables

- Vector art: EPS or PDF with embedded fonts.
- Raster minimums: **300 dpi** colour/greyscale halftones, **500 dpi** combination line/halftone, **1000 dpi** line art.
- Fonts: Arial, Times New Roman, Symbol or Courier; uniform lettering and sizing.
- Number sequentially in order of appearance. Captions carry a brief title plus description, and define every symbol and abbreviation.
- Files over 10 MB are uploaded separately.
- Do not supply GIF, BMP, PICT or WPG.
- Tables must be **editable text, not images**; no vertical rules, no cell shading; notes below the table body.

This project writes `figures/` as **600 dpi PNG**, which clears all three raster
minimums. If a reviewer or the production office asks for vector art, the
figures are ggplot objects and can be re-saved as PDF from the same scripts.

## Declarations

- **Competing interest** — required, also completed in the submission system. Standard nil wording: "The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper."
- **Funding** — Elsevier wording: "This work was supported by the [agency] [grant number xxxx];". If none: "This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors."
- **Generative AI** — must be declared at submission and published with the article. Wording: "During the preparation of this work the author(s) used [NAME OF TOOL] in order to [REASON]. After using this tool, the author(s) reviewed and edited the content as needed and take(s) full responsibility for the content of the publication." Basic grammar, spelling and punctuation checks need no declaration. AI tools cannot be listed as authors.
- **CRediT** — a role statement per author, using the 14 CRediT terms verbatim.
- **Authorship** — all authors must have made substantial contributions to conception and design, acquisition of data, or analysis and interpretation of data.
- **Data availability** — a data statement is created in the submission flow; give the repository and DOI.

## Files uploaded separately at submission

- Highlights, as a **Word file**, file type "Highlights"
- Supplementary material (`supplementary_1.docx`, `supplementary_2.docx`), published exactly as supplied
- Declaration of competing interest form
- Figures over 10 MB
- Graphical abstract, if used — optional, minimum 531 × 1328 px (h × w), TIFF/EPS/PDF/MS Office

## Before submitting — check against this project

- [ ] Title, abstract (≤250 w), keywords (≤6) filled in, in `manuscript.qmd` YAML
- [ ] Author list, ORCIDs and affiliations updated in **all three** of `manuscript.qmd`, `supplementary_1.qmd` and `supplementary_2.qmd`
- [ ] Highlights written, 3–5, all ≤85 characters (render checks this)
- [ ] Body ≤5000 words (the `wordcount` chunk reports it; confirm in Word)
- [ ] Every reported number comes from `paper/_analysis.R`, none typed as a literal
- [ ] CRediT roles assigned for every author
- [ ] Funding, competing interest, generative AI and data availability statements completed
- [ ] OSF DOI minted and substituted for the `[[TODO: OSF DOI]]` placeholders
- [ ] `figures/` and `results/` regenerated from a clean run, since neither is tracked in git
- [ ] English consistent throughout — British *or* American, not mixed

## Sources

- [Guide for authors — Journal of Archaeological Science](https://www.sciencedirect.com/journal/journal-of-archaeological-science/publish/guide-for-authors) (word limits, article types, in-text citation rule, review process)
- [Elsevier "Your Paper Your Way" guide for authors](https://www.elsevier.com/subject/next/guide-for-authors) (structure, artwork, tables, references, supplementary material, declarations)
- [Elsevier — Highlights](https://www.elsevier.com/highlights) (3–5 bullets, 85 characters, separate Word file)
- [Elsevier — use of generative AI in writing](https://www.elsevier.com/about/policies-and-standards/the-use-of-generative-ai-and-ai-assisted-technologies-in-writing-for-elsevier) (declaration wording and placement)
