# Versioned contaminant-genus lists

A released list is never edited in place: a correction is a new version with a new `list_id`, and the earlier version
stays in the package unchanged, so that results produced with it can be reproduced. `bactrace list-contaminant-lists`
shows every packaged list and synonym table with its version and status.

| list_id | Status | Genera | Notes |
|---|---|---|---|
| `salter2014_table1_v2` | CURRENT (default, matched first) | 92 | Genus content identical to Salter et al. 2014, *BMC Biol* 12:87, Table 1 (92 genera). Unchanged since the validated release candidate; a test pins the file's SHA-256. |
| `extended_reagent_list_v2` | CURRENT (default, matched after `salter2014_table1_v2`) | 7 | Genera reported as reagent or kit contaminants outside Salter Table 1, plus four Salter Table 1 genera. Every genus has its source and location in the file (`genus_sources`). Version 1 without the five genera that have no established source (see below). |
| `genus_synonyms_v2` | CURRENT (default) | 2 synonyms | Methylorubrum → Methylobacterium and Cutibacterium → Propionibacterium, both applied by default. Version 1 without its two optional entries (see below). |
| `extended_reagent_list_v1` | SUPERSEDED-BUT-REPRODUCIBLE (superseded by `extended_reagent_list_v2`) | 12 | The list of the validated release candidate, byte-identical to it. Default before 1.0.0. |
| `genus_synonyms_v1` | SUPERSEDED-BUT-REPRODUCIBLE (superseded by `genus_synonyms_v2`) | 4 synonyms | The synonym table of the validated release candidate, byte-identical to it. Default before 1.0.0. |
| `salter2014_table1_v1` | SUPERSEDED-BUT-REPRODUCIBLE (superseded by `salter2014_table1_v2`) | 89 | Version 1 of the transcription. It includes Geobacillus and Staphylococcus, which are not in Table 1, and lacks Abiotrophia, Brevibacillus, Brochothrix, Facklamia and Streptococcus. The file is byte-identical to the validated release candidate (SHA-256 `d99cbfd3…97e3`, pinned); these differences are shown by `bactrace list-contaminant-lists` from the code registry. |

The status `SUPERSEDED-BUT-REPRODUCIBLE` is recorded in the code (`bactrace.contamination.LIST_REGISTRY`), not in the
list files, so the historical files stay byte-identical. Tests pin the SHA-256 of every packaged list file
(`tests/test_list_versions.py`, `tests/test_release_1_0_0.py`).

**Default configuration (since 1.0.0).** `contamination.lists` is `salter2014_table1_v2`, then
`extended_reagent_list_v2`; `contamination.synonyms` is `genus_synonyms_v2`. Before 1.0.0 the default named
`extended_reagent_list_v1` and `genus_synonyms_v1`. Every output records the list ids and versions actually used
(`summary.json` `qc.contaminant_lists` and `qc.synonym_table`, `report.md`, `report.html`, `config_used.json`).

## Reproducing historical flags (version 1 lists)

To reproduce results made with the release candidates, before the 1.0.0 default switch, name the version 1 lists in a
configuration file and pass it with `--config`:

```json
{
 "contamination": {
  "lists": ["salter2014_table1_v2", "extended_reagent_list_v1"],
  "synonyms": "genus_synonyms_v1"
 }
}
```

```sh
bactrace run ... --config historical_lists.json --out results_v1_lists
bactrace flag-genera --table groups.tsv --genus-column genus --config historical_lists.json --out flags.tsv
```

With this configuration Agrobacterium, Ensifer, Herminiimonas, Shinella and Sinorhizobium are flagged
`extended_reagent_list` again, exactly as in the validated release candidate (commit
`c9368fdb483c742e460ae18062792db39d2abeb9`). On the synthetic example, the configuration reproduces all 17 deterministic
expected files of that commit byte for byte, including the configuration hash `927cd73a…`. This is tested by
`tests/test_list_versions.py::test_config_naming_the_v1_lists_reproduces_the_historical_synthetic_outputs` against
`tests/data/expected_v1_lists/`. Results made with `salter2014_table1_v1` are reproduced in the same way, by naming it in
`contamination.lists`.

## Provenance per list and version

**`salter2014_table1_v2`** (default). The 92 genera of Salter et al. 2014, Table 1. The file is unchanged since the
validated release candidate (SHA-256 `0055af2e…d948`, pinned).

**`salter2014_table1_v1`** (superseded). The first transcription of Table 1, with the differences listed in the table
above. It is kept for reproducibility. The file is byte-identical to the validated release candidate (SHA-256
`d99cbfd3…97e3`, pinned; genus-name hash also pinned). Its own `status` text is the historical one; the corrected
status, which lists the differences from Table 1, is recorded in `bactrace.contamination.LIST_REGISTRY` and shown by
`bactrace list-contaminant-lists`.

**`extended_reagent_list_v1`** (superseded). Assembled from several kitome and contamination reports, without a
source for each genus; the file says that literature support must be checked by the user. It contains the seven genera
of version 2 plus Agrobacterium, Ensifer, Herminiimonas, Shinella and Sinorhizobium. File SHA-256 `fcf438d8…5c73`, equal
to the validated release candidate.

**`extended_reagent_list_v2`** (default). Version 1 minus five genera, with a source and location for every genus
(`genus_sources`), from the literature check of 2026-12-08:
- Achromobacter: Salter 2014, Results text (not Table 1); Weyrich 2019, Table 1 and Discussion §4.4.
- Aminobacter: Salter 2014, Results text.
- Sphingobacterium: Glassing 2016, Table 2 (MoBio PowerSoil kit; reported as lot-dependent).
- Bosea, Caulobacter, Microbacterium and Pelomonas: Salter 2014 Table 1; also Olomu 2020, Results (Caulobacter) and
  Glassing 2016, Table 1 (Pelomonas). They are also in `salter2014_table1_v2`, which is matched first, so in the
  default configuration they are labelled `salter2014`.

The `label` is unchanged (`extended_reagent_list`), so flag labels are the same in both versions.

**Citation caveat.** Each `genus_sources` entry has a `verification` field. It records that the source was read through
a tool that summarises web pages (PMC full text), and that the table or text location has not yet been checked by eye
against the published article. Check the locations before citing them.

**`genus_synonyms_v1`** (superseded). Four entries. Two are applied by default (Methylorubrum → Methylobacterium,
Cutibacterium → Propionibacterium) and two are optional (`apply_by_default` = false): Agrobacterium → Rhizobium and
Sinorhizobium → Ensifer. File SHA-256 `c04f1819…de88`, equal to the validated release candidate.

**`genus_synonyms_v2`** (default). The two default-applied entries of version 1, unchanged in effect. Their `relation`
texts now give the citations and say that only part of the old genus was reclassified:
- Methylorubrum (Green & Ardley 2018): the *M. extorquens* group. Accepted by LPSN and NCBI; GTDB is inconsistent.
- Cutibacterium (Scholz & Kilian 2016): the cutaneous species. Accepted by LPSN, NCBI and GTDB.

The sources are the LPSN genus pages and NCBI Taxonomy; the papers themselves were not opened. Methylobacterium and
Propionibacterium remain valid genera.

## What the Salter et al. 2014 Table 1 genera are

Salter et al. 2014 Table 1 lists the genera detected by 16S rRNA gene sequencing in negative "blank" controls. These
were DNA-extraction and PCR reagent controls, including an ultrapure-water PCR control, processed alongside
human-derived samples at three laboratories over four years. Table 1 does **not** come from the paper's separate
*Salmonella bongori* dilution-series experiment.

The genera come from 16S amplicon data. They are not derived from proteomic data and are not a validated contaminant
catalogue. A listed genus has been reported as a reagent or laboratory contaminant; that does not make a particular
detection contamination.

**Verification of `salter2014_table1_v2`.** A literature-provenance check (2026-12-08) compared the list with Table 1
of the PubMed Central version of the article (PMC4228153). It found the same 92 genera: no genus missing, no extra
genus and no spelling difference. The Acidobacteria row of Table 1 names no genus ("predominantly unclassified
Acidobacteria Gp2") and therefore contributes none.

The check read the article through a tool that summarises web pages; nobody compared the list with the typeset PDF.
The owner should check Table 1 against the PDF before citing the list as verified. The current taxonomy of the 92
genera was not checked, except for the entries in the synonym table and Wautersiella. LPSN treats Wautersiella as a
heterotypic synonym of Empedobacter; no synonym entry is shipped for it.

## What changed from version 1 to version 2, and why

**`extended_reagent_list_v2`: five genera removed.** Agrobacterium, Ensifer, Herminiimonas, Shinella and
Sinorhizobium were removed. The reason: the provenance check found no publication reporting them as reagent or kit
contaminants. The sources it could read were Salter 2014, Glassing 2016, Weyrich 2019, Olomu 2020 and the main text
of Sheik 2018. For Herminiimonas, the only report found concerns contamination of biopharmaceutical processes, not
reagents or kits. Some candidate sources could not be read, so a citation may exist: Eisenhofer 2019, Sheik 2018
Table S1, Stinson 2019, Minich 2018 and de Goffau 2018. A removed genus should come back only in a new list version,
with a citation and a location.

With the default configuration, these five genera are no longer flagged. They are still flagged with the version 1
configuration shown above.

**`genus_synonyms_v2`: two optional entries removed.** Both had `apply_by_default` = false, so they affected results
only with `contamination.apply_all_synonyms` = true.
- *Agrobacterium → Rhizobium.* The recorded relation ("proposed synonymy, contested") could not be verified. LPSN and
  NCBI Taxonomy keep Agrobacterium and Rhizobium as separate genera. Young et al. 2001 transferred Agrobacterium
  species into Rhizobium, which would make Rhizobium, not Agrobacterium, the current name. The entry's label
  `salter2014_synonym` was misleading.
- *Sinorhizobium → Ensifer.* The direction was reversed: in LPSN, Ensifer is the correct name and Sinorhizobium a
  heterotypic synonym. Neither genus is in `extended_reagent_list_v2`.

**Effect on the shipped examples.** No scientific value changes in the synthetic example or the PXD055981
demonstration. The synthetic data contain none of the five removed genera. The only bacterial genus of PXD055981 is
Escherichia, which is in `salter2014_table1_v2`. Four synthetic expected files record the list ids, versions and
configuration hash, and were regenerated for the 1.0.0 default (see `examples/synthetic/README.md`).

**History of this change.** During 1.0.0 preparation the version 1 files (the two of the previous default
configuration, and the `status` text of `salter2014_table1_v1`) were first edited in place. These edits were reverted
before release: all three version 1 files are byte-identical to the validated release candidate again, the
corrections are the version 2 files, and the corrected status texts are in the code registry.

## Using your own list

- Write a JSON file with `list_id`, `label`, `version`, `status`, `citation` and `genera`, and name it in
  `contamination.lists`.
- Never edit a released list in place. Add a new version instead.

**Matching.** Genus names are matched case-insensitively, in the lists, the synonym table and your own lists
(`ralstonia`, `RALSTONIA` and `Ralstonia` are the same genus). `bactrace flag-genera` adds the column
`contaminant_genus_canonical` to its output: the listed genera among those in the row, spelled as in the contaminant
list and joined by the `--separator`. A genus matched through a synonym is reported under the name used in the list.
The protein-group tables written by `run`, `qc` and `stats` are unchanged.

## References

- Salter SJ, Cox MJ, Turek EM, et al. Reagent and laboratory contamination can critically impact sequence-based
  microbiome analyses. *BMC Biol.* 2014;12:87. doi:10.1186/s12915-014-0087-z
- Glassing A, Dowd SE, Galandiuk S, Davis B, Chiodini RJ. Inherent bacterial DNA contamination of extraction and
  sequencing reagents may affect interpretation of microbiota in low bacterial biomass samples. *Gut Pathog.*
  2016;8:24. doi:10.1186/s13099-016-0103-7
- Weyrich LS, Farrer AG, Eisenhofer R, et al. Laboratory contamination over time during low-biomass sample analysis.
  *Mol Ecol Resour.* 2019;19(4):982-996. doi:10.1111/1755-0998.13011
- Olomu IN, Pena-Cortes LC, Long RA, et al. *BMC Microbiol.* 2020;20:157. doi:10.1186/s12866-020-01839-y
- Green PN, Ardley JK. *Int J Syst Evol Microbiol.* 2018;68:2727-2748. doi:10.1099/ijsem.0.002856
- Scholz CF, Kilian M. *Int J Syst Evol Microbiol.* 2016;66:4422-4432. doi:10.1099/ijsem.0.001367
