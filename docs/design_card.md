# Design card: kestrelasm (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.342 | 0.542 |
| metaflye | 0.247 | 0.292 |
| metaspades | 0.534 | 0.625 |
| myloasm | 0.424 | 0.750 |
| megahit | 0.875 | 0.875 |

megahit explains the largest share of this tool's components alone (0.875).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.000; counting it as unexplained gives 0.200.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| coverage_model | Long-read fragments are subsampled using median abundance of sampled canonical k-mers counted across all loaded fragments, with inverse-abundance retention transformed by a global length-weighted quality distribution and implemented with a deterministic hashed draw. | The read_set_balancing family fits, but no method fits literally: kmer_abundance_read_subsampling requires keeping a read only when some k-mers are rare in the reads seen so far, whereas this procedure uses whole-dataset counts and can retain abundant fragments according to abundance and quality. It is neither a median cutoff nor percentile cutoffs, and using unlisted would not repair the mismatch with the method description. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 149 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
