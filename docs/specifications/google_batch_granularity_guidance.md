# Google Batch Granularity Guidance

## Purpose

This note captures the current understanding of where atomic Nextflow process boundaries remain valuable and where they become a performance anti-pattern on Google Batch. It is intended as a follow-on specification for future profile-specific execution changes, not as a mandate to rewrite the pipeline immediately.

The tension is real:

- nf-core conventions favor small, atomic, reusable, testable process boundaries.
- Google Batch favors fewer, heavier tasks whose useful runtime is large relative to scheduler, container, and remote I/O overhead.

This document separates those concerns:

- keep logical module boundaries where they add meaning, reuse, or testability
- avoid paying cloud task overhead for boundaries that mostly exist as implementation adapters

## Scope

This guidance applies primarily to the `test,googlebatch` profile and to future Google Batch execution tuning for this repository.

It does not assume the same choices are optimal for:

- local Docker execution
- HPC schedulers with shared filesystems
- larger production datasets whose task runtimes are much longer

## Observed Cloud Cost Model

For this pipeline on Google Batch, short tasks pay significant fixed overhead:

- Batch job submission and scheduling latency
- container startup latency
- foreign file staging into remote work directories
- remote logging and metadata writes
- remote output materialization and index discovery

As a result, task boundaries that are cheap on HPC can become disproportionately expensive on Google Batch, especially when the task payload itself runs for only a few seconds.

## Design Principle

Preserve atomicity when the boundary represents a meaningful unit of computation.

Collapse or avoid boundaries when the boundary mostly represents:

- probing
- copying
- reshaping
- bookkeeping
- tiny transformations whose cloud overhead dominates useful compute

The practical target for Google Batch is not maximal fusion. It is coarse-enough execution granularity.

## Boundaries To Keep Atomic

These boundaries should usually remain separate, even on Google Batch, unless profiling later proves otherwise.

### 1. Tool phases with distinct biological or analytical meaning

Keep boundaries that correspond to different analysis semantics, for example:

- variant normalization
- ID standardization
- common-variant intersection
- cohort merge
- INFO tag recomputation
- PLINK conversion
- marker QC
- sex imputation
- PCA

Reasoning:

- they represent natural checkpoints in the analysis
- failures are easier to localize
- outputs are meaningful for testing and review
- these steps may still be reusable in other workflows

### 2. Steps with materially different resource profiles

Keep separate processes when CPU, memory, disk, or runtime characteristics differ enough that separate scheduling still provides value.

Examples:

- `bcftools` transformation steps versus downstream `plink` steps
- low-memory filtering versus heavier merge or PCA steps

Reasoning:

- separate resource declarations remain useful
- cloud scheduling overhead may still be justified by better placement and clearer failure handling

### 3. Steps whose outputs are stable contracts consumed in multiple places

Keep atomic boundaries where the emitted data contract is intentionally used downstream by multiple consumers or where the output artifact is itself a valuable interface.

Examples:

- finalized per-source cleaned VCF tuples
- finalized merged cohort VCF tuples
- finalized PLINK bed/bim/fam tuples

Reasoning:

- these outputs are workflow-level interfaces, not just temporary glue
- collapsing them increases coupling between unrelated downstream logic

### 4. Boundaries that anchor focused nf-test coverage

Keep atomic leaves when the isolated unit test is valuable and reflects a real contract.

Reasoning:

- nf-test works best when the tested unit has a clear input and output contract
- losing that boundary can make regressions harder to interpret

## Cloud Anti-Patterns

The following patterns are likely anti-patterns on Google Batch for this repository, especially for small test datasets.

### 1. Copy-only or rename-only helper processes

Avoid separate processes whose main purpose is to copy files, rename outputs, or materialize deterministic filenames that are already implied by an upstream module contract.

Repository example:

- the removed `EXTRACT_ISEC_SHARED_VARIANTS` helper in `MERGE_COMMON_VARIANTS_PER_CONTIG`

Why this is a cloud anti-pattern:

- it pays full task startup cost for almost no useful compute
- it adds another container requirement and another remote task boundary
- it creates another point of cloud-specific failure without adding analytical value

Preferred alternative:

- resolve deterministic upstream outputs directly in workflow wiring when the upstream contract is stable and well-tested

### 2. Probe-only helper tasks for lightweight file inspection

Avoid scattering tiny file inspection tasks into separate Batch jobs when the information is only used to confirm obvious local shape or filename expectations.

Examples include:

- repeated tiny index checks
- trivial metadata extraction that could travel with existing tuples

This does not mean validation is unnecessary. It means validation should be proportionate to cloud task cost.

Preferred alternatives:

- derive metadata once and propagate it
- absorb trivial checks into an adjacent real task when that does not muddy the contract
- reserve standalone validation for failures that must stop the pipeline early and clearly

### 3. Per-contig scatter for tiny fixtures

Per-contig scatter is often reasonable for production-scale inputs, but it is usually a poor fit for tiny integration fixtures on Google Batch.

Why this is a cloud anti-pattern:

- each contig launches a mostly identical task stack
- startup and staging dominate useful runtime
- many tiny jobs make progress appear slow even when nothing is computationally difficult

Preferred alternatives for cloud validation:

- smaller smoke workflows that exercise one edge end to end
- grouped-contig execution for test profiles
- profile-specific reduced scatter width

### 4. Multi-step helper chains around a short main task

Avoid patterns where a short, meaningful tool invocation is wrapped by several even shorter preparatory or post-processing tasks.

Repository examples to watch for:

- small preprocessing tasks around `bcftools` operations
- extract, summarize, or reshape steps that exist only to adapt filenames or tiny side artifacts

Preferred alternative:

- attach the lightweight bookkeeping to the meaningful task when that bookkeeping is inseparable from the task output contract

### 5. Cloud task boundaries created only for software organization

If a boundary exists mainly because the code is easier to read that way, that does not automatically justify a separate Google Batch task.

The module can remain logically separate while the execution plan becomes coarser.

Preferred alternatives:

- keep the module interface
- adjust how subworkflows compose or group those modules on the cloud profile

## Repo-Specific Guidance

### Keep atomic

The following categories should generally remain distinct units:

- source-level VCF cleanup as a meaningful stage
- common-variant intersection versus cohort merge versus post-merge INFO cleanup
- conversion from merged VCF to PLINK
- marker QC versus sex imputation versus PCA

These stages are analytically meaningful and already have useful test surfaces.

### Candidates to avoid or collapse on Google Batch

The following categories are the first places to look when cloud overhead is dominating runtime:

- copy-only helpers
- tiny index-inspection or metadata-probing tasks
- one-contig-per-job scatter on small test fixtures
- helper tasks that only produce bookkeeping artifacts that could be emitted by the main step

Recent examples already aligned with this guidance:

- duplicate-count generation moved into `FILTER_DUPLICATE_VARIANT_IDS`
- copy-only extraction of `bcftools isec` outputs removed from `MERGE_COMMON_VARIANTS_PER_CONTIG`

## Concrete Candidate Logical Groupings

The sections above describe the principle. This section names specific current subworkflow slices that could be regrouped for Google Batch execution if cloud overhead continues to dominate runtime.

These are not all equally attractive. The list is ordered from more concrete and lower-risk candidates to more speculative or profile-specific ones.

### High-confidence candidates

These are the first places to look because the current steps are strictly linear, short-running, and mostly consumed only by the immediately adjacent step.

#### 1. Normalize-source inspection and validation bundle

Current structure:

- `GATHER_METADATA`
- `OPTIONAL_SPLIT_VCF_SOURCE`
- `VALIDATE_NORMALIZED_VCF_SOURCE`

Specific internal steps to reconsider:

- `INSPECT_VCF_INDEX_PAIR` inside `GATHER_METADATA`
- `INSPECT_VCF_INDEX_PAIR` inside `VALIDATE_NORMALIZED_VCF_SOURCE`

Potential new logical grouping:

- `NORMALIZE_AND_VALIDATE_SOURCE_LAYOUT`

What this grouping would do:

- inspect the original source pair once
- decide whether the input needs splitting
- perform the optional split
- validate the resulting normalized per-contig outputs before emitting the final normalized tuples

Why this is attractive on Google Batch:

- the same low-cost inspection module currently appears twice in the same high-level normalization slice
- the intermediate inspection artifacts are not an important downstream contract
- the value is in the final normalized tuples, not in paying for two separate inspection task families

Boundary to preserve:

- keep the emitted output of the grouped stage as `normalized_tuples`
- do not merge this grouped stage directly into downstream single-source cleanup yet

#### 2. Single-source canonicalization bundle

Current structure inside `CLEAN_SINGLE_SOURCE_VCF`:

- `BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE`
- `SET_VARIANT_IDS`
- `BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE`
- `FILTER_DUPLICATE_VARIANT_IDS`
- `BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE`

Potential new logical grouping:

- `CANONICALIZE_SINGLE_SOURCE_VCF`

Recommended grouping boundary:

- strongest grouping candidate: `SET_VARIANT_IDS` + `BCFTOOLS_QUERY_IDS_CLEAN_SINGLE_SOURCE` + `FILTER_DUPLICATE_VARIANT_IDS` + `BCFTOOLS_PLUGINFIXPLOIDY_CLEAN_SINGLE_SOURCE`
- optional broader grouping for cloud-only testing: include `BCFTOOLS_NORM_CLEAN_SINGLE_SOURCE` as well

Why this is attractive on Google Batch:

- these steps form a strict serial chain over the same per-contig file
- several of the intermediate outputs mainly exist to feed the next step
- the main contract consumed downstream is the final cleaned tuple, not the intermediate query output or duplicate-ID text file

Boundary to preserve:

- preserve the final `cleaned_tuples` contract
- continue emitting duplicate-count artifacts if they remain part of the debugging or QC surface
- keep `BCFTOOLS_NORM` conceptually distinct in the spec even if a cloud profile later chooses to execute it inside the same grouped task

#### 3. Marker-exclusion discovery bundle

Current structure inside `PLINK_MARKER_QC`:

- `PLINK_MISSING`
- `PLINK_EXTRACT_MISSING_ARTIFACTS`
- `PLINK_HWE_QC`
- `PLINK_EXTRACT_HWE_EXCLUSIONS`
- `PLINK_PRUNE_LONG_RANGE_LD`
- `PLINK_EXTRACT_LD_EXCLUSIONS`
- `PLINK_MERGE_EXCLUSIONS`

Potential new logical grouping:

- `DISCOVER_MARKER_QC_EXCLUSIONS`

What this grouping would do:

- compute missingness-driven exclusions
- compute HWE-driven exclusions
- compute long-range-LD exclusions
- merge them into one combined exclusion list

Why this is attractive on Google Batch:

- most of these tasks exist to manufacture exclusion files rather than a stable external dataset
- the intermediate text artifacts are operationally useful, but not obviously worth separate Batch scheduling boundaries
- the real downstream contract is the combined exclusion set and the QC summaries

Boundary to preserve:

- keep `PLINK_EXCLUDE_QC`, `PLINK_INDEPPAIRWISE_QC`, and `PLINK_EXTRACT_QC` as a separate downstream unit for now
- keep final emitted artifacts such as `miss_ex`, `hwe_ex`, `ld_ex`, `ex`, `lhist`, and `ihist` even if their generation becomes a single grouped task

### Medium-confidence candidates

These are plausible cloud-specific groupings, but they cut across more meaningful analytical boundaries. They should be treated as profile-specific execution options rather than immediate defaults.

#### 4. Common-variant merge refinement bundle

Current structure inside `MERGE_COMMON_VARIANTS_PER_CONTIG`:

- `BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG`
- `BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG`
- `BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG`
- `BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG`
- `BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG`

Potential new logical grouping:

- `REFINE_COMMON_VARIANTS_PER_CONTIG`

Recommended grouping boundary:

- keep `BCFTOOLS_ISEC_COMMON_VARIANTS_PER_CONTIG` separate
- consider grouping `BCFTOOLS_MERGE_COMMON_VARIANTS_PER_CONTIG` + `BCFTOOLS_ANNOTATE_STRIP_INFO_COMMON_VARIANTS_PER_CONTIG` + `BCFTOOLS_PLUGINFILLTAGS_COMMON_VARIANTS_PER_CONTIG` + `BCFTOOLS_VIEW_COMMON_VARIANTS_PER_CONTIG`

Why this is attractive on Google Batch:

- once `isec` has produced the paired source files, the remaining steps are a mostly linear refinement chain over one per-contig cohort dataset
- the downstream consumer mainly cares about the final filtered common VCF tuple

Why this is only medium-confidence:

- these steps represent distinct analytical semantics: merge, strip stale INFO, recompute INFO, then filter
- keeping them separate still has debugging and test value

Boundary to preserve:

- keep `isec` separate because it is a natural analytical checkpoint and a useful failure boundary

#### 5. Final marker-QC application bundle

Current structure inside `PLINK_MARKER_QC`:

- `PLINK_EXCLUDE_QC`
- `PLINK_INDEPPAIRWISE_QC`
- `PLINK_EXTRACT_QC`

Potential new logical grouping:

- `APPLY_MARKER_QC_AND_PRUNE`

Why this is attractive on Google Batch:

- these steps are strictly serial and operate over the same filtered PLINK dataset
- the main downstream contract is the final `qc_pruned_tuples`

Why this is only medium-confidence:

- `PLINK_INDEPPAIRWISE_QC` and `PLINK_EXTRACT_QC` are often understandable as separate checkpoints
- the retained `prune_in` and removed `prune_out` lists are still useful debugging artifacts

Boundary to preserve:

- continue emitting `prune_in` and `prune_out` even if execution becomes coarser

#### 6. Sex-imputation and sex-filter discovery bundle

Current structure inside `PLINK_SEX_IMPUTATION`:

- `PLINK_IMPUTE_SEX`
- `PLINK_EXTRACT_SEX_CALLS`
- `PLINK_ASSOC_FISHER`
- `PLINK_EXTRACT_SEX_EXCLUSIONS`

Potential new logical grouping:

- `IMPUTE_SEX_AND_DISCOVER_SEX_EXCLUSIONS`

Why this is attractive on Google Batch:

- the steps are short and strictly serial for one PLINK dataset
- the real downstream surface is the sex-imputed PLINK tuple plus final sex exclusion markers and donor classifications

Why this is only medium-confidence:

- the sexcheck report and confident/ambiguous donor outputs are meaningful review artifacts
- the association stage is analytically interpretable on its own

Boundary to preserve:

- keep the emitted contracts for `sexcheck`, `sex_confident_keep`, `sex_ambiguous_samples`, and `sex_ex`

### Lower-confidence or explicitly profile-specific candidates

These are not immediate recommendations, but they are reasonable future cloud-profile experiments.

#### 7. Grouped-contig execution instead of one-contig-per-job

Current structure:

- source normalization emits one tuple per requested contig
- cleanup, common-variant merge, and some downstream logic then repeat the same task stack per contig

Potential new logical grouping:

- grouped contig batches such as `chr1-5`, `chr6-10`, `chrX`, or a single grouped test batch for tiny fixtures

Why this is attractive on Google Batch:

- it attacks the largest orchestration multiplier directly
- it reduces repeated container startup and remote staging

Why this is lower-confidence:

- it changes channel shape and test fixtures more substantially than the earlier candidates
- it is probably appropriate as a profile-specific scatter policy rather than as a structural default

#### 8. Pre-merge per-chromosome source files into one monolithic source file per cohort

Current structure:

- each source enters normalization and cleanup as separate per-contig files
- the pipeline then repeats cleanup and common-variant discovery over many contig-scoped tuples
- `CONCAT_COMMON_VARIANTS` only happens after per-contig common-variant discovery is already complete

Potential new logical grouping:

- `PRECONCAT_SOURCE_VCFS`
- or a broader cloud-specific stage such as `PREPARE_MONOLITHIC_SOURCE_VCFS`

What this grouping would do:

- take the individual per-chromosome files for one source
- validate ordering and index compatibility once
- concatenate them into one monolithic source-level VCF or BCF
- push later cleanup and comparison stages to operate on one larger source artifact rather than many tiny contig artifacts

Why this is attractive on Google Batch:

- it attacks scatter at the source rather than only collapsing later helper boundaries
- it can convert many tiny per-contig Batch jobs into a much smaller number of heavier tasks
- it reduces repeated staging and container startup on the same source dataset

Why this is only profile-specific for now:

- it changes the basic data-shape assumption of the current workflow, which is intentionally contig-oriented early in the pipeline
- it may reduce natural parallelism for large real datasets where per-contig execution is still beneficial
- it changes where contig validation, duplicate handling, and downstream pairing happen
- it may require revisiting memory, scratch-space, and indexing assumptions for larger concatenated source files

Key tradeoffs to document before implementation:

- whether cleanup should operate on the monolithic source file or still split internally after a single early concat
- whether `bcftools norm`, duplicate-ID handling, and `fixploidy` scale acceptably on one larger source file for the expected production inputs
- whether a cloud-only monolithic path should preserve the current contig-aware metadata contract for downstream stages
- whether the monolithic artifact should be VCF, compressed BCF, or another format chosen specifically to reduce cloud I/O cost

Recommended interpretation:

- treat this as a cloud-profile execution strategy, not as the new default workflow shape
- consider it only after the smaller and lower-risk boundary reductions have been evaluated, unless cloud overhead remains overwhelmingly dominated by per-contig scatter

#### 9. Top-level cloud execution bundles

Potential cloud-specific stage bundles:

- `SOURCE_PREP_AND_CLEANUP`: normalization plus single-source canonicalization for one source
- `COMMON_VARIANT_DISCOVERY`: per-contig common-variant intersection plus refinement
- `PLINK_PREP_AND_QC`: VCF-to-PLINK conversion plus marker-QC discovery and application
- `SEX_FILTER_AND_PCA`: sex imputation, sex-marker discovery, and PCA

Why this is lower-confidence:

- these bundles are probably too coarse for the default workflow design
- they may still be useful as a cloud-optimized orchestration layer that preserves the existing atomic modules under the hood

## Proposed Merge Order

If this repository pursues coarser Google Batch execution, the order below is the least disruptive path.

1. Fold repeated inspection and other probe-only helper work into adjacent real stages.
2. Group single-source canonicalization steps that form a strict serial chain over one file.
3. Group marker-exclusion discovery steps that mainly manufacture intermediate exclusion lists.
4. Consider grouping post-`isec` common-variant refinement if cloud overhead is still dominant.
5. Revisit grouped-contig execution only after the smaller boundary reductions have been measured.

## Recommended Decision Rules

When deciding whether to preserve a boundary on Google Batch, ask:

1. Does this step do enough real work that startup overhead is a small fraction of runtime?
2. Does the boundary represent a meaningful biological or analytical contract?
3. Does the step need its own resource shape or failure semantics?
4. Is the emitted output reused downstream in a way that justifies a stable interface?
5. Would merging this step into an adjacent one materially reduce cloud overhead without hiding important behavior?

If the answers are mostly no, the boundary is a good candidate to collapse or avoid on the cloud profile.

## Profile Strategy

The preferred direction is not to abandon nf-core-style modularity. It is to separate logical modularity from cloud execution granularity.

Recommended strategy:

- keep atomic module implementations where they provide reuse and focused tests
- preserve stable data contracts at meaningful stage boundaries
- use profile-specific subworkflow composition to reduce cloud task count
- reduce scatter width for small cloud validation workloads
- keep a very small Google Batch smoke test separate from a more realistic integration test

## Proposed Follow-On Specification Items

Future follow-on work can build from this note in a narrower, testable way.

### 1. Cloud-specific scatter policy

Specify which stages may remain per-contig on Google Batch and which should use grouped contigs or unsplit execution for test-scale inputs.

### 2. Lightweight helper-step audit

Review local modules and subworkflows for helper steps whose main cost is cloud orchestration overhead rather than analysis.

### 3. Cloud smoke profile

Define a minimal Google Batch profile that validates:

- launcher configuration
- container startup
- GCS staging
- one meaningful downstream stage

without requiring the full highly scattered test workflow.

### 4. Stage runtime thresholds

Define a rough runtime threshold below which standalone Google Batch tasks should be treated skeptically unless they provide clear analytical value.

## Non-Goals

This note does not recommend:

- merging all steps into monolithic processes
- abandoning nf-core conventions across the repository
- changing production behavior solely based on tiny integration-fixture performance

The goal is to make cloud execution coarser where that improves throughput and reliability without erasing meaningful workflow structure.