# Data card: Davis and KIBA

Provenance and access conditions for the raw inputs. Findings derived from them are in
[../docs/DATA_AUDIT.md](../docs/DATA_AUDIT.md); exact digests are in
[MANIFEST.json](MANIFEST.json).

## What is here

Two kinase drug–target affinity benchmarks, in the variant used by the DTI prediction literature,
so results are comparable with published work on the same files.

| Dataset | Shape | Label | Scale direction |
|---|---|---|---|
| Davis | 68 drugs × 442 kinase assays, complete | Kd (nM); pKd derived | higher pKd = stronger |
| KIBA | 2,111 drugs × 229 proteins, 24.46 % observed | KIBA score (transformed) | higher = stronger |

## Retrieval

* **Immediate source:** <https://github.com/hkmztrk/DeepDTA>, directory `data/`
* **Pinned commit:** `a546a8433a6822e958f36171c4356ad6f414d623` (a commit, never a branch, so the
  bytes are reproducible)
* **Retrieved:** 2026-12-24
* **Command:** `bash scripts/fetch_raw_data.sh`
* **Integrity:** SHA-256 of every file is pinned in `src/affinitylens/data/sources.py` and checked
  by `affinitylens data verify`, which every loader path runs first. GitHub's own blob sha1 is
  recorded as a second, independently obtained witness, and the retrieved sizes matched GitHub's
  contents API exactly.

## Original publications

* **Davis** — Davis MI, Hunt JP, Herrgard S, Ciceri P, Wodicka LM, Pallares G, Hocker M,
  Treiber DK, Zarrinkar PP (2011) *Comprehensive analysis of kinase inhibitor selectivity.*
  Nature Biotechnology 29(11):1046–1051. <https://doi.org/10.1038/nbt.1990> (PMID 22037378).
  Assay platform: KINOMEscan (DiscoveRx).
* **KIBA** — Tang J, Szwajda A, Shakyawar S, Xu T, Hintsanen P, Wennerberg K, Aittokallio T (2014)
  *Making sense of large-scale kinase inhibitor bioactivity data sets: a comparative and
  integrative analysis.* J Chem Inf Model 54(3):735–743.
* **The transformed KIBA scale** — He T, Heidemeyer M, Ban F, Cherkasov A, Ester M (2017)
  *SimBoost.* J Cheminform 9:24. <https://doi.org/10.1186/s13321-017-0209-z>
* **The benchmark variant** — Öztürk H, Özgür A, Ozkirimli E (2018) *DeepDTA.* Bioinformatics
  34(17):i821–i829.

## Licensing and access conditions

**The immediate source publishes no licence.** The DeepDTA repository has no `LICENSE` file and
GitHub reports its licence field as null (checked 2026-12-24 via the GitHub API). Absent a
licence, default copyright applies and no redistribution right is granted.

Consequences adopted by this project:

1. **The raw files are not committed and are not redistributed.** `data/raw/` is git-ignored.
   Only the manifest and this card — our own provenance records, containing no dataset content —
   are in version control.
2. **Anyone reproducing this work downloads the files themselves** from the pinned commit, with
   `scripts/fetch_raw_data.sh`. The digests let them confirm they obtained the same bytes.
3. The underlying publications are separately copyrighted by Springer Nature and the ACS. Their
   supplementary tables are not mirrored here either.
4. Where a permissively licensed equivalent matters, ChEMBL document
   [CHEMBL1908390](https://www.ebi.ac.uk/chembl/explore/document/CHEMBL1908390) carries the Davis
   activities under CC BY-SA 3.0. It is **not** currently used; it is recorded as the route to
   resolving the censoring ambiguity in the audit.

This note is a record of what was observed, not legal advice.

## Files

Per-file digests, sizes, URLs and roles are in [MANIFEST.json](MANIFEST.json). In summary, each
dataset directory holds an affinity matrix as plain text, canonical and isomeric SMILES as JSON,
protein sequences as JSON, and a `Y` pickle.

**The `Y` pickles are never loaded.** Unpickling executes whatever the file encodes. Their opcodes
were inspected with `pickletools` without executing them (only `numpy` array reconstruction is
present) and their values were confirmed identical to the text matrices, so the text files are used
throughout and the pickles are retained for provenance alone. `sources.py` marks them
`used=False`.

## Transformations applied by this project

None to the raw bytes: `data/raw/` is made read-only after download and nothing writes to it.

Derived, in memory, by `affinitylens.data.loaders`:

* Davis `pkd = -log10(kd_nm / 1e9)`, added **alongside** the original `kd_nm`, never replacing it.
* Davis `at_assay_ceiling = (kd_nm == 10000)`, a flag describing where the value sits on the
  reporting scale, deliberately **not** named "censored" — see the audit for why that distinction
  matters.
* KIBA unmeasured pairs are omitted from the long table and counted, never imputed.

No deduplication, no merging of conflicting measurements, no thresholding, no filtering.

## Transformations applied upstream, before we received the files

Recorded because they are not reversible from these bytes:

* Davis non-binders, **blank** in the original supplementary table, appear here as `10000` nM.
* Davis holds 68 of the original 72 inhibitors; the four removed and the reason are undocumented.
* KIBA scores are negated and shifted relative to Tang et al.; the shift constant is not recoverable
  from the transformed matrix.

## Phase 2 addition: ChEMBL per-measurement records (Davis)

* **Source:** EMBL-EBI ChEMBL REST API, document `CHEMBL1908390`, 32 pages / 31,824 Kd records.
* **Retrieved:** 2026-12-24 with `scripts/fetch_chembl_davis.sh`; page digests in
  `data/raw/chembl_davis/SHA256SUMS`. **Licence:** CC BY-SA 3.0 (attribution, share-alike); pages are
  not committed.
* **Use:** only to establish which Davis ceiling entries are censored (`docs/SPLITS.md` §1).

## Known limitations

* Davis identifiers encode mutations and phosphorylation that the supplied sequences do not: 442
  identifiers collapse to 379 sequences, and 44.6 % of the affected cells carry conflicting labels.
* 75 KIBA drug identifiers share a canonical SMILES with another identifier.
* Neither dataset's unmeasured pairs may be read as negatives.
