# Archiving this repository to Zenodo

**Status: the DOI is reserved but the record is not published.**
`https://doi.org/10.5281/zenodo.22051140` currently returns *"The persistent identifier
is not registered"*, and the preprint's data availability statement cites it. Publishing
the draft is the one outstanding step. See **What is left** below.

The plan was, and remains, a **standalone Zenodo record**, not linked to GitHub. The DOI
was reserved early so it could go into the preprint; the record stays private until the
preprint posts, then it is published and opened. GitHub gets its own separate link in the
preprint.

> Zenodo's interface has changed since the InvenioRDM migration, so button labels may
> not match exactly. The concepts (reserve DOI, access level, versioning) are stable.

---

## Why not the GitHub integration

Zenodo's GitHub integration only lists and archives **public** repositories, and it is
driven by a release webhook it cannot receive for a private repo. This repo was private
until the preprint went up, so the integration was not usable for the preprint DOI.

Note also that a manual record and a GitHub-integration record are **separate records
with separate concept DOIs**. A manual upload cannot later be folded into a GitHub
integration version chain, so the route chosen here is the one to stay on.

One consequence: `.zenodo.json` in this repo is **never read**, because Zenodo only
parses it through the GitHub integration. It is kept accurate so its values can be copied
into the web form by hand.

---

## What is already done

- Repository is public.
- Tags `v1.0.0`, `v1.1.0`, `v1.2.0` are pushed. `v1.2.1` carries the preprint reference.
- DOI `10.5281/zenodo.22051140` is reserved, and the badge is in `README.md`.
- The preprint is posted: `10.64898/2026.10.12.758633`.
- Upload artifact built from the tag (see below).

## What is left

1. **Rebuild the archive from the current tag**, so the deposit matches what readers see:
   ```bash
   git archive --format=zip --prefix=HaloTag-MOR_DMS-v1.2.1/ -o HaloTag-MOR_DMS-v1.2.1.zip v1.2.1
   ```
   Roughly 210 MB, about 1,470 files. Well under Zenodo's 50 GB per-record limit.
2. **Replace the file on the existing draft.** Do not start a new upload: that would mint
   a different DOI, and the preprint already cites this one.
3. **Publish** the draft. The DOI starts resolving at this point.
4. **Change Access from Restricted to Open.**

Direction matters: opening a restricted record is something you can do yourself;
**closing an open one requires contacting Zenodo support.** Do not publish as Open early.

After publishing, check whether `10.5281/zenodo.22051140` is the concept DOI or the
version DOI for v1 of the record. The paper cites it either way, but only the concept DOI
keeps resolving to the latest version, and `README.md` should say which one it is.

---

## Metadata to paste

`.zenodo.json` holds the intended metadata. Zenodo will not read it for a manual upload,
so enter it by hand; the values are there to copy from.

| Field | Value |
|---|---|
| Title | Code and data for: Distinct activation mechanisms underlie ligand efficacy at a GPCR |
| Upload type | Dataset |
| License | MIT (code) — note the CC BY 4.0 data split in the description |
| Authors | the 19 authors, in paper order, from `CITATION.cff` |
| Keywords | deep mutational scanning; GPCR; mu-opioid receptor; OPRM1; allostery; ligand efficacy; opioids; protein engineering |
| Related identifier | `10.64898/2026.10.12.758633` — relation *is supplement to*, scheme *doi* |
| Related identifier | `https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis` — relation *is supplement to*, scheme *url* |
| Version | 1.2.1 |

This repo is code *and* data; *Dataset* is the better fit given that `data/` and the
supplementary workbook dominate. *Software* is defensible if you would rather emphasise
the code.

---

## How the preprint cites all this

```
Variant count data, scores, and scripts used to analyze data and prepare figures have
been deposited on Github: https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis
and Zenodo: https://doi.org/10.5281/zenodo.22051140. DMS scores and associated
calculations are also included in Supplemental Table 4. A Shiny app has been generated
for exploration and visualization of the mutational scanning datasets:
https://matthewkhoward.com/mor-dms/
```

The GitHub and Shiny links both resolve. The Zenodo link does not, until the steps above
are done.

---

## Updating later

Published files are immutable. To ship a revision, use **New version** on the record —
it mints a new version DOI under the same **concept DOI**.

If you tag a new release here first, rebuild the zip from that tag so the archive and the
repository stay in step.

---

## Still outstanding in the deposit itself

The single-mutant TruPath BRET behind figures 7d–f is deposited as of v1.2.0, in
`data/pharmacology/singles/`. The flow cytometry behind supplemental figure 11b is still
Prism-only and has no deposited source data; `figure_S11/README.md` says so. Worth
resolving **before** publishing the record, since files cannot be edited afterwards
without a new version.
